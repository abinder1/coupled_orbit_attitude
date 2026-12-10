% Copyright (c) 2026 Andrew Binder

function result = phaseFreeEuclidean(options)
    % PHASEFREEEUCLIDEAN Run the Euclidean phase-free CR3BP-to-DE440 homotopy.
    %   result = phaseFreeEuclidean() builds the phase-free problem at the
    %   first lunar perigee (phaseFreeSupport.buildSetup), continues it from
    %   epsilon = 0 to 1 with the constant metric W (eq:pfe-cost) and writes
    %   console.log, result.mat, report.md and figures to
    %   runs/phase_free_homotopy/<timestamp>_euclidean/.
    %   result = phaseFreeEuclidean(options) uses the fields of options over
    %   phaseFreeSupport.defaultOptions, plus output_folder, plot_mode
    %   ('save' or 'off'), hdd_mode and validation_ode.
    %   (docs/derivations/phase_free_homotopy_euclidean.tex)
    arguments
        options (1, 1) struct = struct()
    end

    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    addpath(fullfile(root, 'toolbox'), ...
            fullfile(root, 'external', 'ephem_integrator', 'toolbox'), here);
    defaults = phaseFreeSupport.defaultOptions();
    defaults.plot_mode = 'save';
    defaults.hdd_mode = 'exact';
    defaults.validation_ode = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
    timestamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    defaults.output_folder = fullfile(root, 'runs', 'phase_free_homotopy', ...
                                      [timestamp, '_euclidean']);
    defaults.polish_tolerance = 1e-9;
    defaults.fixed_phase_file = fixedPhaseFile(root);
    names = fieldnames(defaults);
    for k = 1:numel(names)
        if ~isfield(options, names{k})
            options.(names{k}) = defaults.(names{k});
        end
    end
    if ~isfolder(options.output_folder)
        mkdir(options.output_folder);
    end
    diary(fullfile(options.output_folder, 'console.log'));
    cleanup = onCleanup(@() diary('off'));
    started = tic;

    fprintf('Phase-free Euclidean homotopy; output %s\n', options.output_folder);
    setup = phaseFreeSupport.buildSetup(options);
    fprintf(['Halo P_K %.9f; Fourier fit %d harmonics, state error %.2e, ', ...
             'field error %.2e.\n'], setup.period, setup.fit_check.harmonics, ...
            setup.fit_check.state_error, setup.fit_check.field_error);
    closure = sqrt(setup.m_sigma / setup.kepler_stiffness) / setup.mean_rate;
    fprintf(['tau_1 %.9f (perigee ET %.6f), T %.6f (%.3f days), %d segments, ', ...
             'q %d, %d nodes/segment, m_sigma %.4e (closure %.3f T).\n'], ...
            setup.tau1, setup.perigee_et, setup.duration, ...
            setup.duration * options.time_scale / 86400, setup.n, setup.q, ...
            options.quadrature_nodes, setup.m_sigma, closure / setup.duration);

    try
        result = phaseFreeSupport.continuePhaseFree(setup, ...
                                                    'hdd_mode', options.hdd_mode, ...
                                                    'polish_tolerance', ...
                                                    options.polish_tolerance);
        failure = '';
    catch caught
        fprintf('Continuation raised: %s\n', caught.message);
        result = struct();
        failure = caught.message;
    end
    if isempty(failure)
        fprintf('Continuation %s at epsilon %.9g after %.1f min: %s.\n', ...
                ternary(result.converged, 'converged', 'stopped'), ...
                result.final.epsilon, result.elapsed_seconds / 60, result.reason);
        analysis = analyze(setup, result, options);
        analysis.fixed_phase = compareFixedPhase(setup, result, options);
        result.analysis = analysis;
        if ~strcmp(options.plot_mode, 'off')
            plotResult(setup, result, analysis, options);
        end
    else
        analysis = struct();
    end
    elapsed = toc(started);
    setup_saved = rmfield(setup, 'parameters');
    save(fullfile(options.output_folder, 'result.mat'), 'result', 'setup_saved', ...
         'options', 'elapsed', '-v7.3');
    writeReport(setup, result, analysis, options, failure, elapsed);
    fprintf('Done in %.1f min; report %s\n', elapsed / 60, ...
            fullfile(options.output_folder, 'report.md'));
end

function analysis = analyze(setup, result, options)
    % Independent continuity check, synchronous comparison and dense samples.
    final = result.final;
    epsilon = final.epsilon;
    n = setup.n;
    unit = [options.length_scale * ones(3, 1); ...
            options.length_scale / options.time_scale * ones(3, 1)];

    % Re-propagate each segment (state only) at the validation tolerance.
    defects = zeros(6, n - 1);
    dense_t = [];
    dense_x = [];
    rhs = @(t, x) coa.shooting.homotopyDynamics(t, x, epsilon, setup.parameters);
    for i = 1:n
        times = linspace(setup.mesh(i), setup.mesh(i + 1), 120);
        [~, Y] = ode113(rhs, times, final.states(:, i), options.validation_ode);
        Y = Y';
        if i < n
            defects(:, i) = Y(:, end) - final.states(:, i + 1);
        end
        dense_t = [dense_t, times(1:end - 1)]; %#ok<AGROW>
        dense_x = [dense_x, Y(:, 1:end - 1)]; %#ok<AGROW>
    end
    analysis.defect_position_km = max(vecnorm(defects(1:3, :) .* unit(1:3)), [], ...
                                      'includenan');
    analysis.defect_velocity_ms = 1e3 * max(vecnorm(defects(4:6, :) .* unit(4:6)), ...
                                            [], 'includenan');
    analysis.defect_max = max(abs(defects(:)));
    if n == 1
        analysis.defect_position_km = 0;
        analysis.defect_velocity_ms = 0;
        analysis.defect_max = 0;
    end
    analysis.dense_t = dense_t;
    analysis.dense_x = dense_x;

    % Synchronous comparison: same trajectory, delta = 0 (fixed-phase limit).
    evaluation = final.evaluation;
    synchronous = phaseFreeSupport.evaluateCost(setup, final.states(:), ...
                                                zeros(size(final.phase)), epsilon);
    analysis.cost = evaluation.J;
    analysis.cost_synchronous = synchronous.J;
    analysis.max_error = max(evaluation.nodes.error_norm);
    analysis.max_error_synchronous = max(synchronous.nodes.error_norm);
    analysis.max_position_error_km = maxPositionError(setup, evaluation) * ...
                                     options.length_scale;
    analysis.max_position_error_synchronous_km = ...
        maxPositionError(setup, synchronous) * options.length_scale;
    analysis.synchronous_nodes = synchronous.nodes;
    analysis.sigma_min = evaluation.sigma_min;
    analysis.sigma_max = evaluation.sigma_max;
    analysis.sigma_end = evaluation.sigma_end;
    analysis.delta_end = evaluation.nodes.delta(end);
    analysis.constraint_norm = norm(evaluation.c, Inf);
end

function file = fixedPhaseFile(root)
    % The saved fixed-phase perigee run at the same epoch, if available
    % (runs/ is git-ignored; a worktree falls back to the main checkout).
    run = fullfile('runs', 'ephemeris_halo', '20261208_043927_763', 'perigee.mat');
    candidates = {fullfile(root, run), ...
                  fullfile(fileparts(fileparts(fileparts(root))), run)};
    file = '';
    for k = 1:numel(candidates)
        if isfile(candidates{k})
            file = candidates{k};
            return
        end
    end
end

function comparison = compareFixedPhase(setup, result, options)
    % Evaluate the saved fixed-phase epsilon = 1 trajectory with this cost:
    % propagate it from its patches to this mesh, then minimize J over the
    % phase nodes only (Newton on dJ/dd with the exact H_dd).
    comparison = struct('available', false);
    if isempty(options.fixed_phase_file) || result.final.epsilon ~= 1
        return
    end
    saved = load(options.fixed_phase_file, 'data_product');
    product = saved.data_product;
    scales = setup.parameters.ephemeris.scales;
    patch_tau = (product.patch_et - scales.origin_et) / scales.time;
    states = product.patch_pulsating;
    mesh = setup.mesh(1:setup.n);
    keep = patch_tau >= mesh(1) - 1e-9;
    patch_tau = patch_tau(keep);
    states = states(:, keep);
    if isempty(patch_tau) || abs(patch_tau(1) - mesh(1)) > 1e-6
        return
    end
    rhs = @(t, x) coa.shooting.homotopyDynamics(t, x, 1, setup.parameters);
    x = zeros(6, setup.n);
    for i = 1:setup.n
        source = find(patch_tau <= mesh(i) + 1e-12, 1, 'last');
        if abs(patch_tau(source) - mesh(i)) < 1e-12
            x(:, i) = states(:, source);
        else
            [~, Y] = ode113(rhs, [patch_tau(source), mesh(i)], states(:, source), ...
                            options.validation_ode);
            x(:, i) = Y(end, :)';
        end
    end
    if patch_tau(end) < setup.mesh(end) - 1e-9
        return
    end
    phase = zeros(setup.n * setup.q, 1);
    synchronous = phaseFreeSupport.evaluateCost(setup, x(:), phase, 1);
    for iteration = 1:8
        evaluation = phaseFreeSupport.evaluateCost(setup, x(:), phase, 1);
        phase = phase - evaluation.Hdd \ evaluation.gd;
    end
    evaluation = phaseFreeSupport.evaluateCost(setup, x(:), phase, 1);
    comparison = struct('available', true, 'file', options.fixed_phase_file, ...
                        'cost_synchronous', synchronous.J, ...
                        'cost_phase_optimal', evaluation.J, ...
                        'phase_gradient', norm(evaluation.gd, Inf), ...
                        'max_error', max(evaluation.nodes.error_norm), ...
                        'max_position_error_km', ...
                        maxPositionError(setup, evaluation) * options.length_scale, ...
                        'continuity', norm(evaluation.c, Inf), ...
                        'start_difference_km', ...
                        norm(x(1:3, 1) - result.final.states(1:3, 1)) * ...
                        options.length_scale, ...
                        'max_patch_difference', ...
                        max(vecnorm(x(1:3, :) - result.final.states(1:3, :))) * ...
                        options.length_scale, ...
                        'nodes', evaluation.nodes);
end

function value = maxPositionError(setup, evaluation)
    % Largest position part of S over the quadrature nodes.
    nodes = evaluation.nodes;
    reference = phaseFreeSupport.fourierEval(setup.fit, nodes.theta);
    value = max(vecnorm(nodes.position - reference(1:3, :)));
end

function plotResult(setup, result, analysis, options)
    folder = options.output_folder;
    days = options.time_scale / 86400;
    nodes = result.final.evaluation.nodes;
    t_days = (nodes.t - setup.tau1) * days;

    % Trajectory against the halo (pulsating position vs CR3BP halo).
    halo = phaseFreeSupport.fourierEval(setup.fit, linspace(0, setup.period, 600));
    figure_handle = figure('Visible', 'off', 'Position', [100, 100, 1100, 480]);
    pairs = {[1, 2], [1, 3]};
    labels = 'xyz';
    for p = 1:2
        subplot(1, 2, p);
        plot(halo(pairs{p}(1), :), halo(pairs{p}(2), :), 'k-', 'LineWidth', 1.5);
        hold on;
        plot(analysis.dense_x(pairs{p}(1), :), analysis.dense_x(pairs{p}(2), :), ...
             'r-', 'LineWidth', 0.8);
        patches = result.final.states;
        plot(patches(pairs{p}(1), :), patches(pairs{p}(2), :), 'bo', 'MarkerSize', 4);
        axis equal;
        grid on;
        xlabel(labels(pairs{p}(1)));
        ylabel(labels(pairs{p}(2)));
    end
    legend('CR3BP halo', sprintf('epsilon = %.3g', result.final.epsilon), 'patches', ...
           'Location', 'best');
    sgtitle('Phase-free Euclidean solution vs halo (pulsating frame)');
    exportgraphics(figure_handle, fullfile(folder, 'trajectory.png'));
    close(figure_handle);

    % Phase correction and rate error.
    figure_handle = figure('Visible', 'off', 'Position', [100, 100, 900, 600]);
    subplot(2, 1, 1);
    plot(t_days, nodes.delta, 'b.-');
    grid on;
    ylabel('\delta (Kepler time)');
    hold on;
    xline((setup.mesh - setup.tau1) * days, ':');
    subplot(2, 1, 2);
    plot(t_days, nodes.sigma, 'r.-');
    grid on;
    ylabel('\sigma');
    xlabel('days from perigee');
    xline((setup.mesh - setup.tau1) * days, ':');
    exportgraphics(figure_handle, fullfile(folder, 'phase.png'));
    close(figure_handle);

    % Asynchronous and synchronous state errors.
    figure_handle = figure('Visible', 'off', 'Position', [100, 100, 900, 420]);
    semilogy(t_days, nodes.error_norm, 'b.-', t_days, ...
             analysis.synchronous_nodes.error_norm, 'k--');
    grid on;
    xlabel('days from perigee');
    ylabel('||S|| (scaled units)');
    legend('phase-free \theta(\tau)', 'synchronous (\delta = 0)', 'Location', 'best');
    exportgraphics(figure_handle, fullfile(folder, 'error.png'));
    close(figure_handle);

    % Cost and conditioning along the continuation.
    history = result.history;
    if ~isempty(history)
        figure_handle = figure('Visible', 'off', 'Position', [100, 100, 900, 600]);
        subplot(2, 1, 1);
        semilogy(history.epsilon, max(history.cost, eps), 'bo-');
        grid on;
        ylabel('J');
        subplot(2, 1, 2);
        semilogy(history.epsilon, abs(history.min_reduced_eig), 'ro-');
        grid on;
        ylabel('|min eig reduced Hessian|');
        xlabel('\epsilon');
        exportgraphics(figure_handle, fullfile(folder, 'cost.png'));
        close(figure_handle);
    end
end

function writeReport(setup, result, analysis, options, failure, elapsed)
    file = fopen(fullfile(options.output_folder, 'report.md'), 'w');
    closer = onCleanup(@() fclose(file));
    days = options.time_scale / 86400;
    closure = sqrt(setup.m_sigma / setup.kepler_stiffness) / setup.mean_rate;
    fprintf(file, '# Phase-free Euclidean homotopy run\n\n');
    fprintf(file, ['Generated by ', ...
                   '`experiments/phase_free_homotopy/phaseFreeEuclidean.m` ', ...
                   '(derivation ', ...
                   '`docs/derivations/phase_free_homotopy_euclidean.tex`).\n\n']);
    fprintf(file, '## Settings\n\n| Setting | Value |\n|---|---|\n');
    row = @(name, value) fprintf(file, '| %s | %s |\n', name, value);
    row('Start epoch tau_1 (first lunar perigee)', ...
        sprintf('%.9f solver, ET %.6f', setup.tau1, setup.perigee_et));
    row('Duration T', ...
        sprintf('%.6f solver = %.3f days = %g revolutions of Kepler time', ...
                setup.duration, setup.duration * days, ...
                setup.mesh_lambda(end) / setup.period));
    row('Halo period P_K (Kepler time)', sprintf('%.9f', setup.period));
    row('Segments n (uniform, fixed)', sprintf('%d', setup.n));
    row('Phase degree q (LGL)', sprintf('%d', setup.q));
    row('Gauss-Legendre nodes per segment', sprintf('%d', options.quadrature_nodes));
    row('Fourier fit', sprintf('%d harmonics; state error %.2e, field error %.2e', ...
                               setup.fit_check.harmonics, ...
                               setup.fit_check.state_error, ...
                               setup.fit_check.field_error));
    row('W', mat2str(diag(options.weights)'));
    row('m_sigma', sprintf('%.4e (slip_fraction %.3g; orbit-mean k = %.4e)', ...
                           setup.m_sigma, options.slip_fraction, ...
                           setup.kepler_stiffness));
    row('Phase-slip closure time sqrt(m/k)/nbar', ...
        sprintf('%.4f solver = %.3f T', closure, closure / setup.duration));
    row('Segment ODE tolerance', sprintf('%.1e', odeget(options.ode, 'RelTol')));
    row('KKT residual / step tolerance', sprintf('%.1e / %.1e', ...
                                                 options.residual_tolerance, ...
                                                 options.step_tolerance));
    row('H_dd in the KKT Jacobian', options.hdd_mode);
    row('Continuation', strjoin(cellfun(@(f) sprintf('%s=%g', f, ...
                                                     options.continuation.(f)), ...
                                        fieldnames(options.continuation), ...
                                        'UniformOutput', false), ', '));
    row('Wall time', sprintf('%.1f min', elapsed / 60));

    if ~isempty(failure)
        fprintf(file, '\n## Outcome\n\nThe continuation raised an error: %s\n', ...
                failure);
        return
    end
    start = result.start;
    fprintf(file, '\n## Start (eq:pfe-start)\n\n');
    fprintf(file, ['Closed-form KKT residual %.3e (J %.3e, continuity %.3e); ', ...
                   'Newton-corrected at epsilon = 0: %d; after: residual %.3e, ', ...
                   'state shift %.3e.\n'], start.residual_before, start.cost_before, ...
            start.constraint_before, start.corrected, start.residual_after, ...
            start.state_shift);

    log = result.log;
    fprintf(file, '\n## Outcome\n\n');
    fprintf(file, ['- Converged to epsilon = 1: **%d** (final epsilon %.9g; %s)\n', ...
                   '- Attempts %d, accepted %d, rejected %d, residual evaluations ', ...
                   '%d; continuation time %.1f min\n'], ...
            result.converged, result.final.epsilon, result.reason, height(log), ...
            sum(log.accepted), sum(~log.accepted), sum(log.residual_evaluations), ...
            result.elapsed_seconds / 60);
    fprintf(file, ['- Final cost J %.4e; synchronous cost of the same trajectory ', ...
                   '(delta = 0) %.4e\n'], analysis.cost, analysis.cost_synchronous);
    fprintf(file, ['- Max ||S|| %.4e (position %.1f km); synchronous %.4e ', ...
                   '(position %.1f km)\n'], analysis.max_error, ...
            analysis.max_position_error_km, analysis.max_error_synchronous, ...
            analysis.max_position_error_synchronous_km);
    fprintf(file, ['- Final continuity (solver) %.3e; independent ', ...
                   're-propagation at %.0e: max defect %.3e, position %.3f km, ', ...
                   'velocity %.3f m/s\n'], ...
            analysis.constraint_norm, odeget(options.validation_ode, 'RelTol'), ...
            analysis.defect_max, analysis.defect_position_km, ...
            analysis.defect_velocity_ms);
    fprintf(file, ['- sigma: max |sigma| %.4e, min sigma %.4e (monotone phase ', ...
                   'needs > -1: %d), sigma(tau_1 + T) %.3e ', ...
                   '(natural end condition), ', ...
                   'delta(end) %.4e\n'], analysis.sigma_max, analysis.sigma_min, ...
            analysis.sigma_min > -1, analysis.sigma_end, analysis.delta_end);
    polish = result.polish;
    if polish.requested
        fprintf(file, ['- Final polish at fixed epsilon to %.0e: ', ...
                       'converged %d in %d ', ...
                       'iterations (%s); J %.6e -> %.6e; max state change %.3e, ', ...
                       'phase change %.3e (the report uses the polished point ', ...
                       'when it converged)\n'], options.polish_tolerance, ...
                polish.converged, polish.iterations, polish.reason, ...
                polish.cost_before, polish.cost_after, polish.state_change, ...
                polish.phase_change);
    end
    fixed = analysis.fixed_phase;
    fprintf(file, '\n## Comparison with the fixed-phase approach\n\n');
    if fixed.available
        fprintf(file, ['The saved fixed-phase epsilon = 1 solution at the same ', ...
                       'perigee (`%s`) was propagated from its patches to this ', ...
                       'mesh and scored with this cost, minimizing over the phase ', ...
                       'nodes only.\n\n'], fixed.file);
        fprintf(file, '| Quantity | Phase-free (this run) | Fixed-phase run |\n');
        fprintf(file, '|---|---|---|\n');
        fprintf(file, '| J (optimal phase) | %.4e | %.4e |\n', analysis.cost, ...
                fixed.cost_phase_optimal);
        fprintf(file, '| J (synchronous, delta = 0) | %.4e | %.4e |\n', ...
                analysis.cost_synchronous, fixed.cost_synchronous);
        fprintf(file, '| max position error vs halo (km) | %.1f | %.1f |\n', ...
                analysis.max_position_error_km, fixed.max_position_error_km);
        fprintf(file, '| continuity on this mesh | %.2e | %.2e |\n', ...
                analysis.constraint_norm, fixed.continuity);
        fprintf(file, ['\nStart-state position difference %.1f km; largest patch ', ...
                       'position difference %.1f km.\n'], ...
                fixed.start_difference_km, fixed.max_patch_difference);
    else
        fprintf(file, 'No saved fixed-phase run was available for comparison.\n');
    end

    fprintf(file, '\n## Accepted path\n\n');
    fprintf(file, ['| epsilon | J | max c | stationarity | min sigma | ', ...
                   'max abs sigma | sigma end | max S | min eig H_red | ', ...
                   'max eig H_red |\n']);
    fprintf(file, '|---|---|---|---|---|---|---|---|---|---|\n');
    history = result.history;
    for k = 1:height(history)
        fprintf(file, ['| %.6f | %.3e | %.2e | %.2e | %.3e | %.3e | %.2e | ', ...
                       '%.3e | %.3e | %.3e |\n'], history{k, :});
    end
    fprintf(file, ['\n## Attempts\n\n| attempt | step | epsilon | iterations | ', ...
                   'accepted | reason |\n|---|---|---|---|---|---|\n']);
    for k = 1:height(log)
        fprintf(file, '| %d | %.4g | %.6f | %d | %d | %s |\n', log.attempt(k), ...
                log.step(k), log.epsilon(k), log.iterations(k), log.accepted(k), ...
                log.reason(k));
    end
    fprintf(file, ['\n## Figures\n\n![trajectory](trajectory.png)\n\n', ...
                   '![phase](phase.png)\n\n![error](error.png)\n\n', ...
                   '![cost](cost.png)\n']);
end

function value = ternary(condition, yes, no)
    if condition
        value = yes;
    else
        value = no;
    end
end
