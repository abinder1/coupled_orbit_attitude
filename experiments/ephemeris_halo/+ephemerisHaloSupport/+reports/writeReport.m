% Copyright (c) 2026 Andrew Binder

function writeReport(result, reference, validation, metadata, options)
    % WRITEREPORT Write the single-epoch numerical and visual review report.
    %   ephemerisHaloSupport.reports.writeReport(result, reference, validation,
    %   metadata, options) writes report.md next to the saved run and figures.
    filename = fullfile(options.output_folder, 'report.md');
    [file, message] = fopen(filename, 'w');
    if file < 0
        error('ephemerisHaloSupport:reports:writeReport:OpenFailed', '%s', message);
    end
    cleanup = onCleanup(@() fclose(file));
    writeOutcome(file, result, reference, validation, metadata, options);
    writeChecks(file, validation, options);
    writeAssessment(file, validation, options);
    writeFigureLinks(file, options);
    writeReproducibility(file, result, metadata, options);
    clear cleanup;
end

function writeOutcome(file, result, reference, validation, metadata, options)
    % WRITEOUTCOME Title and Outcome section: convergence, validation, cost, timing.
    attempt_log = result.log;
    variables = coa.shooting.packVariables(reference);
    final = coa.shooting.packVariables(result.patches);
    delta = final - variables;
    cost = validation.cost.final;
    first = validation.retained_first;
    anchor_error_s = (result.patches.epochs(first) - metadata.perigee_tau) * ...
                     options.time_scale;
    fprintf(file, '# Single-epoch DE440 halo homotopy\n\n');
    fprintf(file, '## Outcome\n\n');
    fprintf(file, '- Continuation: **%s**, final epsilon %.17g; %s.\n', ...
            string(result.converged), result.path(end).epsilon, result.reason);
    fprintf(file, '- Overall validation: **%s** ', string(validation.passed));
    if options.enforce_cost_limit
        fprintf(file, '(including the cost limit; ');
    else
        fprintf(file, '(cost is a benchmark, not a gate; ');
    end
    if ~options.enforce_frame_check
        fprintf(file, 'the frame cross-check is reported, not a gate; ');
    end
    fprintf(file, 'independent solver-unit threshold %.1e).\n', ...
            options.validation_tolerance);
    fprintf(file, '- Perigee ET/TDB: `%.9f` s past J2000; anchor error %.6g s.\n', ...
            metadata.perigee_et, anchor_error_s);
    fprintf(file, '- %d accepted steps, %d rejected/refined attempts, ', ...
            numel(result.path) - 1, sum(~attempt_log.accepted));
    fprintf(file, '%d attempt residual evaluations; %.1f s elapsed.\n', ...
            sum(attempt_log.residual_evaluations), metadata.elapsed_seconds);
    fprintf(file, '- Final weighted cost: %.12g; maximum absolute shooting ', cost);
    fprintf(file, 'variable displacement: %.12g (mixed solver units).\n\n', ...
            norm(delta, Inf));
    if options.enforce_cost_limit
        cost_label = 'limit';
    else
        cost_label = 'benchmark';
    end
    fprintf(file, ['- Maximum accepted-path weighted cost: %.12g ', ...
                   '(%s %.12g; within: %d).\n\n'], ...
            validation.cost.maximum, cost_label, validation.cost.limit, ...
            validation.cost.passed);
end

function writeChecks(file, validation, options)
    % WRITECHECKS Independent numerical checks and the per-patch continuity table.
    fprintf(file, '## Independent numerical checks\n\n');
    fprintf(file, '| Measure | Result |\n|---|---:|\n');
    fprintf(file, ['| Maximum segment state defect ', ...
                   '(solver infinity norm) | %.6e |\n'], ...
            validation.max_segment_error);
    fprintf(file, '| Maximum epoch defect (solver time) | %.6e |\n', ...
            validation.max_epoch_error);
    frame_role = 'gate';
    if ~options.enforce_frame_check
        frame_role = 'reported, not a gate';
    end
    fprintf(file, ['| Inertial-frame cross-check (solver infinity norm; %s) ', ...
                   '| %.6e |\n'], frame_role, validation.max_frame_error);
    fprintf(file, ['| Ballistic versus shooting maximum position ', ...
                   'deviation | %.6g km |\n'], ...
            validation.ballistic_position_km);
    fprintf(file, ['| Ballistic versus shooting maximum velocity ', ...
                   'deviation | %.6g m/s |\n\n'], ...
            validation.ballistic_velocity_ms);
    fprintf(file, ['Segment defects come from independent state-only ode113 ', ...
                   'propagations of pulsatingRotating. The frame check compares ', ...
                   'a separately integrated EMB-inertial ballistic arc with ', ...
                   'the transformed pulsating ballistic arc. Ballistic drift ', ...
                   'is a measured stability diagnostic, not a pass criterion.\n\n']);
    if ~options.enforce_frame_check
        fprintf(file, ['The frame cross-check is not a gate here either. The ', ...
                       'default halo''s unstable multiplier is about 267 per ', ...
                       'revolution, so over %d retained revolutions round-off ', ...
                       'grows past any useful threshold, and two integrations ', ...
                       'of the same arc separate whatever the frame maps do.\n\n'], ...
                options.retained_revolutions);
    end
    fprintf(file, '### Per-patch continuity\n\n');
    fprintf(file, ['Each segment is independently propagated to its end; ', ...
                   'the defect is propagated state minus the next patch at ', ...
                   'the segment end epoch. Position defects are EMB-inertial ', ...
                   'Euclidean distances in meters. The state infinity norm ', ...
                   'uses mixed pulsating solver units and is the gate metric.\n\n']);
    fprintf(file, '| Segment | End patch | State infinity norm | Position (m) |\n');
    fprintf(file, '|---:|---:|---:|---:|\n');
    for k = 1:numel(validation.segment_error)
        fprintf(file, '| %d | %d | %.9e | %.9e |\n', k, k + 1, ...
                validation.segment_error(k), validation.segment_position_m(k));
    end
    fprintf(file, '\n');
end

function writeAssessment(file, validation, options)
    % WRITEASSESSMENT Assessment and limitations section.
    fprintf(file, '## Assessment and limitations\n\n');
    if validation.passed
        checked = 'continuity and frame-consistency';
        if ~options.enforce_frame_check
            checked = 'continuity';
        end
        fprintf(file, ['The corrected arcs meet the stated coarse %s ', ...
                       'threshold. This checks internal ', ...
                       'numerical consistency, not external ephemeris truth ', ...
                       'or long-term orbital stability. '], checked);
    else
        fprintf(file, ['One or more configured validation gates failed; ', ...
                       'the run must not be treated as validated. ']);
    end
    padding_after = options.revolutions - options.padding_before - ...
                    options.retained_revolutions;
    fprintf(file, ['The retained arc begins at the perigee anchor, with %d ', ...
                   'Kepler revolutions of padding before and %d after the ', ...
                   '%d retained revolutions. Analytic dynamics Jacobians and ', ...
                   'the Gauss-Newton approximation are used. DE440 ', ...
                   'granule-edge sensitivity is not assessed, and this run ', ...
                   'covers only the perigee start epoch.\n\n'], ...
            options.padding_before, padding_after, options.retained_revolutions);
end

function writeFigureLinks(file, options)
    % WRITEFIGURELINKS Figures and data section: links to the run's files.
    fprintf(file, '## Figures and data\n\n');
    fprintf(file, '- [Continuation diagnostics](path.png)\n');
    fprintf(file, '  ([vector PDF](path.pdf))\n');
    fprintf(file, '- [Retained geometry](geometry.png)\n');
    fprintf(file, '  ([vector PDF](geometry.pdf))\n');
    fprintf(file, '- [Independent validation](validation.png)\n');
    fprintf(file, '  ([vector PDF](validation.pdf))\n');
    fprintf(file, '- [Per-patch continuity](patch-defects.png)\n');
    fprintf(file, '  ([vector PDF](patch-defects.pdf))\n');
    fprintf(file, '- [MATLAB result and metadata](perigee.mat)\n');
    if options.save_continuation_frames
        fprintf(file, '- [Accepted-step snapshots](continuation-frames/)\n');
    end
    fprintf(file, '- [Console transcript](console.log)\n\n');
end

function writeReproducibility(file, result, metadata, options)
    % WRITEREPRODUCIBILITY Reproducibility section: revisions, data and settings.
    fprintf(file, '## Reproducibility\n\n');
    fprintf(file, '- COA revision: `%s` (dirty: %d).\n', ...
            metadata.coa_revision, metadata.coa_dirty);
    fprintf(file, '- emframe revision: `%s` (dirty: %d).\n', ...
            metadata.emframe_revision, metadata.emframe_dirty);
    fprintf(file, '- DE440 header: `%s`; records: `%s`.\n', ...
            metadata.header_file, metadata.records_file);
    fprintf(file, '- mu = %.16g; L* = %.12g km; T* = %.12g s.\n', ...
            metadata.mu, options.length_scale, options.time_scale);
    fprintf(file, '- %d padded revolutions, %d segments/revolution, ', ...
            options.revolutions, options.per_revolution);
    fprintf(file, '%d retained revolutions; margin %.3g days.\n', ...
            options.retained_revolutions, options.epoch_margin_days);
    fprintf(file, '- Residual and step tolerances: %.3e and %.3e; ', ...
            result.options.residual_tolerance, result.options.step_tolerance);
    if isfield(options.continuation, 'landing_tolerance')
        fprintf(file, 'residual tolerance at epsilon 1: %.3e; ', ...
                options.continuation.landing_tolerance);
    end
    fprintf(file, 'validation RelTol %.3e, AbsTol %.3e.\n', ...
            odeget(options.validation_ode, 'RelTol'), ...
            odeget(options.validation_ode, 'AbsTol'));
    fprintf(file, '- Continuation RelTol %.3e, AbsTol %.3e; ', ...
            odeget(options.segment.ode, 'RelTol'), ...
            odeget(options.segment.ode, 'AbsTol'));
    fprintf(file, 'initial arclength step %.3g.\n', ...
            options.continuation.initial_step);
    fprintf(file, ['- The MAT file contains weights, full continuation log, ', ...
                   'patches, dense trajectories, solver options and metadata.\n']);
end
