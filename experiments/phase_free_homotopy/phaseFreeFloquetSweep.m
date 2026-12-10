% Copyright (c) 2026 Andrew Binder

function table_out = phaseFreeFloquetSweep(sweep, options)
    % PHASEFREEFLOQUETSWEEP Stress sweeps of the Euclidean and Floquet metrics.
    %   table_out = phaseFreeFloquetSweep(sweep) runs one named sweep of the
    %   phase-free homotopy (docs/derivations/phase_free_homotopy_floquet.tex)
    %   with three metrics per setting: Euclidean W = I, Floquet "c"
    %   D = (d1, 1, 0.1, 0.1, 10, 0.1) and Floquet "d" (dc = ds = 0 with start
    %   pins, eq:pff-mode-pins), d1 = orbit-mean h'' h' (phase closure match).
    %   Sweeps:
    %     span      revolutions 2, 4, 8, 12, 16
    %     msigma    slip_fraction 0.3, 0.1, 0.03, 0.01, 0.003 (4 revolutions)
    %     msigma_low  slip_fraction 1e-3, 3e-4, 1e-4 (4 revolutions)
    %     combo     8 and 16 revolutions x slip 0.1, 0.003, one fixed step of 1
    %     oneshot   fixed steps 0.25, 0.5, 1 from epsilon 0 (4 revolutions)
    %     phase     theta0 = 0, 1/4, 1/2, 3/4 of P_K (4 revolutions)
    %     dc        Floquet dc = 0 (pinned), 1e-3, 1e-2, 0.1, 1, 10 (8 revolutions)
    %     perigee   perigee_index 1 to 4 (4 revolutions)
    %   Each run records the epsilon reached, attempts, rejections, cost,
    %   max |S|, sigma range, the smallest reduced-Hessian eigenvalue and
    %   wall time to results.csv, results.mat and summary.md under
    %   runs/phase_free_homotopy/<timestamp>_floquet_sweep_<sweep>/.
    %   table_out = phaseFreeFloquetSweep(sweep, Name=Value) sets
    %   time_limit (s per run, default 1200), max_steps (default 80) and
    %   metrics (subset of ["euclidean", "c", "d"]).
    arguments
        sweep (1, 1) string
        options.time_limit (1, 1) double {mustBePositive} = 1200
        options.max_steps (1, 1) double {mustBeInteger, mustBePositive} = 80
        options.metrics (1, :) string = ["euclidean", "c", "d"]
    end
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    addpath(fullfile(root, 'toolbox'), here, ...
            fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
    timestamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    folder = fullfile(root, 'runs', 'phase_free_homotopy', ...
                      sprintf('%s_floquet_sweep_%s', timestamp, sweep));
    mkdir(folder);
    diary(fullfile(folder, 'log.txt'));
    cleanup = onCleanup(@() diary('off'));

    settings = sweepSettings(sweep, options.metrics);
    fprintf('Sweep %s: %d runs.\n', sweep, numel(settings));
    rows = cell(numel(settings), 1);
    setups = containers.Map();
    basis = [];
    for k = 1:numel(settings)
        s = settings(k);
        key = sprintf('%g_%g_%g_%d', s.revolutions, s.slip_fraction, ...
                      s.theta0_fraction, s.perigee_index);
        if ~isKey(setups, key)
            base = phaseFreeSupport.defaultOptions();
            base.revolutions = s.revolutions;
            base.slip_fraction = s.slip_fraction;
            base.perigee_index = s.perigee_index;
            base.search_days = 35 + 28 * (s.perigee_index - 1);
            if isempty(basis)
                probe = phaseFreeSupport.buildSetup(base);
                basis = phaseFreeSupport.floquetBasis(probe.halo, probe.period, ...
                                                      probe.mu);
            end
            base.theta0 = s.theta0_fraction * basis.period;
            setups(key) = phaseFreeSupport.buildSetup(base);
        end
        setup = setups(key);
        rows{k} = runOne(setup, basis, s, options);
        row = rows{k};
        fprintf(['[%d/%d] %-10s %-24s eps %.4f %-14s att %3d rej %3d J %.3e ', ...
                 'maxS %.3e sig [%.2e, %.2e] eig %.2e %5.0f s\n'], k, ...
                numel(settings), row.metric, row.label, row.epsilon, row.reason, ...
                row.attempts, row.rejected, row.cost, row.max_error, row.sigma_min, ...
                row.sigma_max, row.min_eig, row.seconds);
        table_out = struct2table([rows{1:k}]);
        writetable(table_out, fullfile(folder, 'results.csv'));
        save(fullfile(folder, 'results.mat'), 'table_out', 'settings');
    end
    writeSummary(table_out, sweep, folder);
end

function settings = sweepSettings(sweep, metrics)
    base = struct('label', "", 'revolutions', 4, 'slip_fraction', 0.1, ...
                  'theta0_fraction', 0, 'perigee_index', 1, ...
                  'step_control', 'adaptive', 'initial_step', 0.2, ...
                  'max_step', 1.1, 'max_iterations', 8, 'metric', "", ...
                  'dc', NaN);
    variants = struct([]);
    switch sweep
        case "span"
            for revolutions = [2, 4, 8, 12, 16]
                v = base;
                v.revolutions = revolutions;
                v.label = sprintf("revs=%d", revolutions);
                variants = [variants, v]; %#ok<AGROW>
            end
        case "msigma"
            for slip = [0.3, 0.1, 0.03, 0.01, 0.003]
                v = base;
                v.slip_fraction = slip;
                v.label = sprintf("slip=%g", slip);
                variants = [variants, v]; %#ok<AGROW>
            end
        case "msigma_low"
            for slip = [1e-3, 3e-4, 1e-4]
                v = base;
                v.slip_fraction = slip;
                v.label = sprintf("slip=%g", slip);
                variants = [variants, v]; %#ok<AGROW>
            end
        case "combo"
            % Long span, stiff phase and a single Newton jump together.
            for revolutions = [8, 16]
                for slip = [0.1, 0.003]
                    v = base;
                    v.revolutions = revolutions;
                    v.slip_fraction = slip;
                    v.step_control = 'fixed';
                    v.initial_step = 1;
                    v.max_step = 1;
                    v.max_iterations = 15;
                    v.label = sprintf("revs=%d slip=%g step=1", revolutions, slip);
                    variants = [variants, v]; %#ok<AGROW>
                end
            end
        case "oneshot"
            for step = [0.25, 0.5, 1]
                v = base;
                v.step_control = 'fixed';
                v.initial_step = step;
                v.max_step = step;
                v.max_iterations = 15;
                v.label = sprintf("fixed step=%g", step);
                variants = [variants, v]; %#ok<AGROW>
            end
        case "phase"
            for fraction = [0, 0.25, 0.5, 0.75]
                v = base;
                v.theta0_fraction = fraction;
                v.label = sprintf("theta0=%g P", fraction);
                variants = [variants, v]; %#ok<AGROW>
            end
        case "perigee"
            for index = 1:4
                v = base;
                v.perigee_index = index;
                v.label = sprintf("perigee %d", index);
                variants = [variants, v]; %#ok<AGROW>
            end
        case "dc"
            settings = struct([]);
            for dc = [0, 1e-3, 1e-2, 0.1, 1, 10]
                v = base;
                v.revolutions = 8;
                v.metric = "dc";
                v.dc = dc;
                v.label = sprintf("dc=%g", dc);
                settings = [settings, v]; %#ok<AGROW>
            end
            return
        otherwise
            error('phaseFreeFloquetSweep:UnknownSweep', 'Unknown sweep %s.', sweep);
    end
    settings = struct([]);
    for v = variants
        for metric = metrics
            v.metric = metric;
            settings = [settings, v]; %#ok<AGROW>
        end
    end
end

function row = runOne(setup, basis, s, options)
    d1 = setup.kepler_stiffness;
    pins = zeros(0, 6);
    metric_fn = setup.metric_fn;
    weights = [];
    switch s.metric
        case "c"
            weights = [d1, 1, 0.1, 0.1, 10, 0.1];
        case "d"
            weights = [d1, 1, 0, 0, 10, 0];
        case "dc"
            weights = [d1, 1, s.dc, s.dc, 10, 0.1];
    end
    if ~isempty(weights)
        metric_fn = phaseFreeSupport.floquetMetric(basis, weights);
        pins = phaseFreeSupport.floquetPins(basis, weights, setup.theta0);
    end
    continuation = struct('step_control', s.step_control, ...
                          'initial_step', s.initial_step, 'max_step', s.max_step, ...
                          'max_corrector_iterations', s.max_iterations, ...
                          'target_iterations', 4, 'max_contraction', 1.5, ...
                          'max_steps', options.max_steps);
    started = tic;
    limit = options.time_limit;
    tracker = containers.Map({'epsilon'}, {0});
    progress = @(event) guard(event, tracker, started, limit);
    row = struct('metric', string(s.metric), 'label', string(s.label), ...
                 'revolutions', s.revolutions, 'segments', setup.n, ...
                 'slip_fraction', s.slip_fraction, 'm_sigma', setup.m_sigma, ...
                 'theta0', setup.theta0, 'perigee_index', s.perigee_index, ...
                 'step_control', string(s.step_control), ...
                 'initial_step', s.initial_step, 'dc', s.dc, 'epsilon', 0, ...
                 'converged', false, 'reason', "", 'attempts', 0, 'rejected', 0, ...
                 'cost', NaN, 'max_error', NaN, 'sigma_min', NaN, 'sigma_max', NaN, ...
                 'min_eig', NaN, 'pins', size(pins, 1), 'seconds', NaN);
    try
        result = phaseFreeSupport.continuePhaseFree(setup, 'metric_fn', metric_fn, ...
                                                    'start_pins', pins, ...
                                                    'continuation', continuation, ...
                                                    'progress_fn', progress);
        history = result.history;
        row.epsilon = result.final.epsilon;
        row.converged = result.converged;
        row.reason = string(result.reason);
        row.attempts = height(result.log);
        row.rejected = sum(~result.log.accepted);
        row.cost = history.cost(end);
        row.max_error = history.max_error(end);
        row.sigma_min = history.sigma_min(end);
        row.sigma_max = history.sigma_max(end);
        row.min_eig = history.min_reduced_eig(end);
    catch failure
        row.reason = "error: " + string(failure.message);
        row.epsilon = tracker('epsilon');
    end
    row.seconds = toc(started);
end

function guard(event, tracker, started, limit)
    % Record the last accepted epsilon and stop runs past the time limit.
    if event.accepted
        tracker('epsilon') = event.epsilon; %#ok<NASGU> handle object
    end
    if toc(started) > limit
        error('phaseFreeFloquetSweep:TimeLimit', 'Run exceeded %g s.', limit);
    end
end

function writeSummary(results, sweep, folder)
    file = fopen(fullfile(folder, 'summary.md'), 'w');
    closer = onCleanup(@() fclose(file));
    fprintf(file, '# Floquet phase-free sweep: %s\n\n', sweep);
    fprintf(file, ['Generated by `experiments/phase_free_homotopy/', ...
                   'phaseFreeFloquetSweep.m`. Metrics: euclidean W = I; ', ...
                   'c D = (d1, 1, .1, .1, 10, .1); d as c with dc = ds = 0 ', ...
                   'and start pins; dc: c with the center weight varied ', ...
                   '(dc = 0 pinned).\n\n']);
    fprintf(file, ['| setting | metric | segments | m_sigma | eps | attempts | ', ...
                   'rejected | J | max S | sigma min | sigma max | min eig | s | ', ...
                   'reason |\n', repmat('|---', 1, 14), '|\n']);
    for k = 1:height(results)
        r = results(k, :);
        fprintf(file, ['| %s | %s | %d | %.3g | %.4f | %d | %d | %.3e | %.3e | ', ...
                       '%.2e | %.2e | %.2e | %.0f | %s |\n'], r.label, r.metric, ...
                r.segments, r.m_sigma, r.epsilon, r.attempts, r.rejected, r.cost, ...
                r.max_error, r.sigma_min, r.sigma_max, r.min_eig, r.seconds, r.reason);
    end
end
