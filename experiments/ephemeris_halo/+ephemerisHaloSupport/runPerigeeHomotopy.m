% Copyright (c) 2026 Andrew Binder

function runPerigeeHomotopy(options)
    % RUNPERIGEEHOMOTOPY Run and persist the perigee-only homotopy experiment.
    %   ephemerisHaloSupport.runPerigeeHomotopy(options) loads DE440, builds a
    %   padded reference with its retained start at perigee, continues, validates,
    %   and writes the result, plots and report to options.output_folder.
    import ephemerisHaloSupport.plots.plotContinuationStep
    import ephemerisHaloSupport.plots.plotHomotopy
    import ephemerisHaloSupport.reports.writeReport

    coa.compiled.requireCurrent();

    % Load DE440 and correct the CR3BP halo at the DE440 Earth-Moon mass ratio.
    started = tic;
    fprintf('Loading DE440 data...\n');
    data = emframe.de440.readConfigured(string(options.config_path));
    force = emframe.makeForceModel(emframe.de440.constants(data));
    mu = coa.orbit.massRatioFromGm(force);
    [halo, period, halo_info] = coa.orbit.correctHalo(options.halo_state, ...
                                                      options.period_guess, mu);
    fprintf('Corrected halo: mu %.12g, period %.12g, residual %.3e.\n', ...
            mu, period, halo_info.final_residual);
    corrected_halo = struct('mu', mu, 'period', period, 'info', halo_info);

    % Anchor the retained arc at the first perigee in the search window.
    perigee.et = firstPerigee(data, options);
    [parameters, perigee.tau] = anchorWindow(data, period, perigee.et, options);
    fprintf('Building %d-revolution reference around retained perigee...\n', ...
            options.revolutions);
    [reference, retained_index] = ...
        ephemerisHaloSupport.paddedReference(halo, period, perigee.tau, ...
                                             parameters, options);
    metadata = makeMetadata(data, corrected_halo, perigee, options);
    save(fullfile(options.output_folder, 'reference.mat'), 'reference', ...
         'metadata', 'options', '-v7.3');
    if options.save_continuation_frames
        plotContinuationStep(reference, reference, 0, 0, options, parameters);
    end

    % Continue from the CR3BP reference to full DE440 dynamics; save even a
    % failed continuation.
    result = continueToEphemeris(reference, retained_index, parameters, options, ...
                                 started);
    metadata.elapsed_seconds = toc(started);
    save(fullfile(options.output_folder, 'continuation.mat'), 'result', ...
         'reference', 'metadata', 'options', '-v7.3');
    if ~result.converged
        error('ephemerisHaloSupport:runPerigeeHomotopy:ContinuationFailed', ...
              'Continuation stopped at epsilon %.9g: %s.', ...
              result.path(end).epsilon, result.reason);
    end

    % Validate, then save the run, its plots and its report.
    fprintf('Continuation reached epsilon = 1; independently validating...\n');
    validation = validateRun(result, reference, retained_index, perigee.tau, ...
                             parameters, options);
    data_product = makeDataProduct(result, validation, parameters, options);
    metadata.elapsed_seconds = toc(started);
    save(fullfile(options.output_folder, 'perigee.mat'), 'result', 'reference', ...
         'validation', 'data_product', 'metadata', 'options', '-v7.3');
    plotHomotopy(result, reference, validation, options, parameters);
    writeReport(result, reference, validation, metadata, options);
    fprintf(['Validation %d: segment %.3e, epoch %.3e, frame %.3e, ', ...
             'maximum cost %.3e, ballistic position %.6g km, velocity %.6g m/s.\n'], ...
            validation.passed, validation.max_segment_error, ...
            validation.max_epoch_error, validation.max_frame_error, ...
            validation.cost.maximum, ...
            validation.ballistic_position_km, validation.ballistic_velocity_ms);
    if ~options.enforce_frame_check
        fprintf(['The frame and ballistic values are reported, not gates: ', ...
                 'the halo is unstable over this arc.\n']);
    end
    if ~validation.passed
        error('ephemerisHaloSupport:runPerigeeHomotopy:ValidationFailed', ...
              'Independent validation exceeded the configured threshold.');
    end
    fprintf('Perigee run result and report saved in %s.\n', options.output_folder);
end

function perigee_et = firstPerigee(data, options)
    % FIRSTPERIGEE ET TDB, s, of the first lunar perigee in the search window.
    % Errors if the window from options.search_start_et holds no perigee.
    prepare = @ephemerisHaloSupport.prepareEpochParameters;
    search_s = options.search_days * coa.util.secondsPerDay();
    [search_parameters, search_start] = ...
        prepare(data, options.search_start_et, search_s, options);
    search_end = search_start + search_s / options.time_scale;
    [perigees, apogees] = ...
        coa.frame.lunarApsides(search_parameters, [search_start, search_end]);
    if isempty(perigees)
        error('ephemerisHaloSupport:runPerigeeHomotopy:NoPerigee', ...
              'No perigee was found in the configured search window.');
    end
    search_scales = search_parameters.ephemeris.scales;
    perigee_et = search_scales.origin_et + perigees(1) * search_scales.time;
    fprintf('First perigee ET %.9f; found %d perigees and %d apogees.\n', ...
            perigee_et, numel(perigees), numel(apogees));
end

function [parameters, perigee_tau] = anchorWindow(data, period, perigee_et, options)
    % ANCHORWINDOW DE440 window for the padded run, and the perigee in its time.
    % The window spans window_margin times the padded revolutions (period in
    % Kepler time), starting window_margin padding revolutions before the
    % perigee; perigee_tau is the perigee in the window's solver time.
    % The margin covers revolutions that run longer in solver time than
    % the estimate from the fixed time scale.
    window_margin = 1.5;
    estimated_period_s = period * options.time_scale;
    prepared_start_et = perigee_et - ...
                        window_margin * options.padding_before * estimated_period_s;
    prepared_span_s = window_margin * options.revolutions * estimated_period_s;
    [parameters, ~] = ...
        ephemerisHaloSupport.prepareEpochParameters(data, prepared_start_et, ...
                                                    prepared_span_s, options);
    scales = parameters.ephemeris.scales;
    perigee_tau = (perigee_et - scales.origin_et) / scales.time;
end

function result = continueToEphemeris(reference, retained_index, parameters, ...
                                      options, started)
    % CONTINUETOEPHEMERIS Continue epsilon from 0 to 1 with the perigee patch fixed.
    % Prints progress during segment propagations and after each attempt
    % (started is the run's tic); the progress callbacks are removed from
    % the saved result options. retained_index is the fixed (perigee) patch;
    % result is continueHomotopy's result.
    fprintf(['Continuing %d segments; progress is printed during segment ', ...
             'propagations and after each continuation attempt.\n'], ...
            numel(reference.durations));
    continuation = options.continuation;
    continuation.progress_fn = @(event) reportAttempt(event, started, reference, ...
                                                      parameters, options);
    segment = options.segment;
    segment.progress_fn = @(event) reportSegment(event, started);
    result = coa.shooting.continueHomotopy(reference, parameters, ...
                                           'fixed_epoch_index', retained_index, ...
                                           'residual_tolerance', ...
                                           options.residual_tolerance, ...
                                           'step_tolerance', options.step_tolerance, ...
                                           'continuation', continuation, ...
                                           'segment', segment);
    result.options.continuation = rmfield(result.options.continuation, 'progress_fn');
    result.options.segment = rmfield(result.options.segment, 'progress_fn');
end

function validation = validateRun(result, reference, retained_index, perigee_tau, ...
                                  parameters, options)
    % VALIDATERUN Independent validation, cost check and perigee-anchor check.
    % validation.passed also requires the cost limit (when enforced) and the
    % retained patch (retained_index) within options.validation_tolerance of
    % perigee_tau, in solver time. validation is validateResult's struct with
    % cost added.
    validation = ephemerisHaloSupport.validateResult(result, parameters, options);
    validation.cost = ephemerisHaloSupport.validateCost(result, reference, ...
                                                        options.cost_limit);
    validation.passed = validation.passed && ...
                        (~options.enforce_cost_limit || validation.cost.passed);
    if ~validation.cost.passed
        fprintf('The accepted path exceeds the weighted cost benchmark.\n');
    end
    if abs(result.patches.epochs(retained_index) - perigee_tau) > ...
            options.validation_tolerance
        validation.passed = false;
        fprintf('Perigee anchor exceeds the validation tolerance.\n');
    end
end

function metadata = makeMetadata(data, corrected_halo, perigee, options)
    % Provenance for the saved run: repository revisions, DE440 files, halo and anchor.
    % corrected_halo holds the corrected halo's mu, period and correctHalo info;
    % perigee holds the anchor's et (ET TDB, s) and tau (solver time).
    root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
    emframe_root = fullfile(root, 'external', 'ephem_integrator');
    [coa_revision, coa_dirty] = ephemerisHaloSupport.repositoryState(root);
    [emframe_revision, emframe_dirty] = ...
        ephemerisHaloSupport.repositoryState(emframe_root);
    [~, header_name, header_ext] = fileparts(data.header_path);
    [~, record_name, record_ext] = fileparts(data.records_path);
    metadata = struct('coa_revision', coa_revision, 'coa_dirty', coa_dirty, ...
                      'emframe_revision', emframe_revision, ...
                      'emframe_dirty', emframe_dirty, ...
                      'header_file', [header_name, header_ext], ...
                      'records_file', [record_name, record_ext], ...
                      'mu', corrected_halo.mu, 'halo_period', corrected_halo.period, ...
                      'halo_info', corrected_halo.info, ...
                      'perigee_et', perigee.et, 'perigee_tau', perigee.tau, ...
                      'search_start_et', options.search_start_et);
end

function product = makeDataProduct(result, validation, parameters, options)
    % Patch and dense states in solver units and EMB J2000 km, km/s, with ET epochs.
    scales = parameters.ephemeris.scales;
    epochs = result.patches.epochs;
    inertial = coa.frame.embInertialStates(epochs, result.patches.states, parameters);
    unit = [options.length_scale * ones(3, 1); ...
            options.length_scale / options.time_scale * ones(3, 1)];
    first = validation.retained_first;
    frame = coa.frame.scales(epochs(first), parameters);
    rotating = emframe.orbit.pulsatingToRotating(result.patches.states(:, first), ...
                                                 frame.separation, ...
                                                 frame.separation_rate);
    product = struct('patch_tau', epochs, ...
                     'patch_et', scales.origin_et + scales.time * epochs, ...
                     'patch_pulsating', result.patches.states, ...
                     'patch_emb_j2000_km_kms', inertial .* unit, ...
                     'dense_tau', validation.times, ...
                     'dense_et', scales.origin_et + scales.time * validation.times, ...
                     'dense_pulsating', validation.pulsating, ...
                     'dense_emb_j2000_km_kms', validation.emb_inertial .* unit, ...
                     'retained_rotating_solver_state', rotating);
end

function reportAttempt(event, started, reference, parameters, options)
    % Print one continuation attempt and save a snapshot frame when it is accepted.
    fprintf(['Attempt %d: epsilon %.9f, step %.4g, corrections %d, ', ...
             'accepted %d, elapsed %.1f min, %s\n'], ...
            event.attempt, event.epsilon, event.step, event.iterations, ...
            event.accepted, toc(started) / coa.util.secondsPerMinute(), event.reason);
    drawnow;
    if event.accepted && options.save_continuation_frames
        count = numel(coa.shooting.packVariables(reference));
        patches = coa.shooting.unpackVariables(event.unknowns(1:count), reference);
        plot_step = @ephemerisHaloSupport.plots.plotContinuationStep;
        plot_step(patches, reference, event.epsilon, event.attempt, options, ...
                  parameters);
    end
end

function reportSegment(event, started)
    % Print segment progress at most every 30 s; a smaller elapsed time means a new run.
    persistent last_report
    elapsed = toc(started);
    if isempty(last_report) || elapsed < last_report || elapsed - last_report >= 30
        fprintf('Working: segment at tau %.6g (duration %.6g), elapsed %.1f min.\n', ...
                event.start_time, event.duration, ...
                elapsed / coa.util.secondsPerMinute());
        last_report = elapsed;
        drawnow;
    end
end
