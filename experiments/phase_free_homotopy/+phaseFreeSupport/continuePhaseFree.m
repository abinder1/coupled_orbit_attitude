% Copyright (c) 2026 Andrew Binder

function result = continuePhaseFree(setup, options)
    % CONTINUEPHASEFREE Continue the phase-free homotopy from CR3BP to DE440.
    %   result = phaseFreeSupport.continuePhaseFree(setup, Name=Value)
    %   continues the KKT system of phaseFreeSupport.kktSystem (eq:pfe-kkt)
    %   in (Z, gamma, epsilon) with coa.shooting.pseudoArclength, starting
    %   from the closed-form point eq:pfe-start at epsilon = 0 (or from
    %   initial_unknowns at initial_epsilon). If the start residual is not
    %   below the tolerance (the integration and Fourier-fit errors make it
    %   inexact), it is first Newton-corrected at fixed epsilon; result.start
    %   records both residuals.
    %   Name-value options:
    %     metric_fn          [W, W_p, W_pp] = metric_fn(theta) (setup.metric_fn)
    %     start_pins         k-by-6 P of eq:pff-mode-pins (default none)
    %     m_sigma            rate weight (setup.m_sigma)
    %     hdd_mode           'exact' (default) or 'gauss_newton' phase block
    %     hxx_mode           'gauss_newton' (default) or 'finite_difference':
    %                        exact Lagrangian state block (step hxx_step, 1e-5)
    %     residual_tolerance, step_tolerance   (setup.options values)
    %     continuation       struct of pseudoArclength options
    %                        (setup.options.continuation)
    %     target             final epsilon (1)
    %     initial_unknowns, initial_epsilon    restart point ([] and 0)
    %     diagnostics        re-evaluate accepted points for the history (true)
    %     polish_tolerance   Newton-polish the last point at fixed epsilon to
    %                        this residual and step (1e-9; [] skips)
    %     polish_ode         segment integration tolerances for the polish,
    %                        tighter than the continuation's so the polished
    %                        point is a KKT point of the true dynamics
    %                        (RelTol = AbsTol = 1e-12)
    %     progress_fn        callback per attempt (default prints one line)
    %   result has path (accepted points: epsilon, states 6-by-n, phase,
    %   multipliers), log, converged, reason, polish, final (last point,
    %   polished if that converged, with its evaluateCost evaluation),
    %   history (table per accepted point:
    %   epsilon, cost, constraint_norm, stationarity_norm, sigma_min,
    %   sigma_max (signed range), sigma_abs_max, sigma_end, max_error,
    %   min_reduced_eig, max_reduced_eig),
    %   start, settings and elapsed_seconds.
    %   (docs/derivations/phase_free_homotopy_euclidean.tex)
    arguments
        setup (1, 1) struct
        options.metric_fn (1, 1) function_handle = setup.metric_fn
        options.start_pins (:, 6) double = zeros(0, 6)
        options.m_sigma (1, 1) double {mustBePositive} = setup.m_sigma
        options.hdd_mode (1, :) char {mustBeMember(options.hdd_mode, ...
                                                   {'exact', 'gauss_newton'})} = 'exact'
        options.hxx_mode (1, :) char {mustBeMember(options.hxx_mode, ...
                                                   {'gauss_newton', ...
                                                    'finite_difference'})} = ...
            'gauss_newton'
        options.hxx_step (1, 1) double {mustBePositive} = 1e-5
        options.residual_tolerance (1, 1) double {mustBePositive} = ...
            setup.options.residual_tolerance
        options.step_tolerance (1, 1) double {mustBePositive} = ...
            setup.options.step_tolerance
        options.continuation (1, 1) struct = setup.options.continuation
        options.target (1, 1) double = 1
        options.initial_unknowns (:, 1) double = []
        options.initial_epsilon (1, 1) double = 0
        options.diagnostics (1, 1) logical = true
        options.polish_tolerance double = 1e-9
        options.polish_ode (1, 1) struct = odeset('RelTol', 1e-12, 'AbsTol', 1e-12)
        options.progress_fn = []
    end

    started = tic;
    problem = struct('setup', setup, 'metric_fn', options.metric_fn, ...
                     'm_sigma', options.m_sigma, 'start_pins', options.start_pins, ...
                     'hdd_mode', options.hdd_mode, 'hxx_mode', options.hxx_mode, ...
                     'hxx_step', options.hxx_step, 'ode', setup.options.ode);
    residual_fn = @(z, epsilon) phaseFreeSupport.kktSystem(z, epsilon, problem);
    polish_problem = problem;
    polish_problem.ode = options.polish_ode;
    polish_fn = @(z, epsilon) phaseFreeSupport.kktSystem(z, epsilon, polish_problem);
    nx = 6 * setup.n;
    nd = setup.n * setup.q;
    nm = 6 * (setup.n - 1) + size(options.start_pins, 1);
    if isempty(options.initial_unknowns)
        unknowns = [setup.start_states; setup.start_phase; zeros(nm, 1)];
    else
        unknowns = options.initial_unknowns;
    end
    epsilon = options.initial_epsilon;

    % Start: check the closed form; Newton-correct at fixed epsilon if needed.
    [residual, ~, ~, start_info] = residual_fn(unknowns, epsilon);
    start = struct('residual_before', norm(residual, Inf), ...
                   'cost_before', start_info.cost, ...
                   'constraint_before', start_info.constraint_norm, ...
                   'stationarity_before', start_info.stationarity_norm, ...
                   'corrected', false, 'newton', []);
    if start.residual_before >= 0.1 * options.residual_tolerance
        tolerance = 0.1 * options.residual_tolerance;
        [unknowns, newton] = ...
            coa.shooting.newtonCorrect(residual_fn, unknowns, epsilon, ...
                                       'residual_tolerance', tolerance, ...
                                       'step_tolerance', options.step_tolerance);
        start.corrected = true;
        start.newton = newton;
        if ~newton.converged
            error('phaseFreeSupport:continuePhaseFree:StartFailed', ...
                  'Start correction failed: %s.', newton.reason);
        end
    end
    [residual, ~, ~, start_info] = residual_fn(unknowns, epsilon);
    start.residual_after = norm(residual, Inf);
    start.cost_after = start_info.cost;
    start.constraint_after = start_info.constraint_norm;
    start.state_shift = norm(unknowns(1:nx) - setup.start_states, Inf);
    start.phase_shift = norm(unknowns(nx + 1:nx + nd), Inf);
    fprintf(['Start at epsilon %.3g: residual %.3e -> %.3e, J %.3e, |c| %.3e, ', ...
             'state shift %.3e.\n'], epsilon, start.residual_before, ...
            start.residual_after, start.cost_after, start.constraint_after, ...
            start.state_shift);

    progress_fn = options.progress_fn;
    if isempty(progress_fn)
        progress_fn = @(event) fprintf(['Attempt %d: epsilon %.9f, step %.4g, ', ...
                                        'iterations %d, accepted %d, ', ...
                                        'elapsed %.1f min %s\n'], ...
                                       event.attempt, event.epsilon, event.step, ...
                                       event.iterations, event.accepted, ...
                                       toc(started) / 60, event.reason);
    end
    settings = options.continuation;
    settings.progress_fn = progress_fn;
    settings.target = options.target;
    settings.residual_tolerance = options.residual_tolerance;
    settings.step_tolerance = options.step_tolerance;
    settings.metric_mask = [true(nx + nd, 1); false(nm, 1)];
    arguments_list = namedArguments(settings);
    [path, log, info] = coa.shooting.pseudoArclength(residual_fn, unknowns, epsilon, ...
                                                     arguments_list{:});

    points = repmat(struct('epsilon', 0, 'states', [], 'phase', [], ...
                           'multipliers', []), numel(path), 1);
    for k = 1:numel(path)
        [states, phase, gamma, beta] = ...
            phaseFreeSupport.splitUnknowns(setup, path(k).unknowns, options.start_pins);
        points(k) = struct('epsilon', path(k).epsilon, ...
                           'states', reshape(states, 6, []), 'phase', phase, ...
                           'multipliers', [gamma; beta]);
    end

    result.path = points;
    result.log = log;
    result.converged = info.converged;
    result.reason = info.reason;
    result.start = start;
    result.settings = rmfield(options, 'progress_fn');
    result.history = table();
    if options.diagnostics
        result.history = pathHistory(setup, problem, path);
    end
    % Optional fixed-epsilon polish of the last point to a tight residual with
    % tight segment integration: the continuation's ODE tolerance leaves
    % metre-level patch defects that a residual tolerance alone cannot remove.
    % A failed polish keeps the unpolished point.
    last = path(end);
    final_unknowns = last.unknowns;
    final_fn = residual_fn;
    result.polish = struct('requested', ~isempty(options.polish_tolerance));
    if result.polish.requested
        [~, ~, ~, before] = polish_fn(last.unknowns, last.epsilon);
        tolerance = options.polish_tolerance;
        [polished, newton] = ...
            coa.shooting.newtonCorrect(polish_fn, last.unknowns, last.epsilon, ...
                                       'residual_tolerance', tolerance, ...
                                       'step_tolerance', tolerance, ...
                                       'max_iterations', 20);
        [~, ~, ~, after] = polish_fn(polished, last.epsilon);
        result.polish = struct('requested', true, 'converged', newton.converged, ...
                               'reason', newton.reason, ...
                               'iterations', newton.iterations, ...
                               'residual_history', newton.residual_history, ...
                               'cost_before', before.cost, 'cost_after', after.cost, ...
                               'state_change', ...
                               norm(polished(1:nx) - last.unknowns(1:nx), Inf), ...
                               'phase_change', ...
                               norm(polished(nx + 1:nx + nd) - ...
                                    last.unknowns(nx + 1:nx + nd), Inf));
        fprintf(['Polish at epsilon %.6g: converged %d in %d iterations (%s), ', ...
                 'J %.6e -> %.6e, state change %.3e, phase change %.3e.\n'], ...
                last.epsilon, newton.converged, newton.iterations, newton.reason, ...
                before.cost, after.cost, result.polish.state_change, ...
                result.polish.phase_change);
        if newton.converged
            final_unknowns = polished;
            final_fn = polish_fn;
        end
    end
    [~, ~, ~, ~, evaluation] = final_fn(final_unknowns, last.epsilon);
    [states, phase] = phaseFreeSupport.splitUnknowns(setup, final_unknowns, ...
                                                     options.start_pins);
    result.final = struct('epsilon', last.epsilon, 'unknowns', final_unknowns, ...
                          'states', reshape(states, 6, []), 'phase', phase, ...
                          'evaluation', evaluation);
    result.elapsed_seconds = toc(started);
end

function history = pathHistory(setup, problem, path)
    % Re-evaluate every accepted point for the cost and conditioning history.
    count = numel(path);
    columns = {'epsilon', 'cost', 'constraint_norm', 'stationarity_norm', ...
               'sigma_min', 'sigma_max', 'sigma_abs_max', 'sigma_end', 'max_error', ...
               'min_reduced_eig', 'max_reduced_eig'};
    values = nan(count, numel(columns));
    nv = 6 * setup.n + setup.n * setup.q;
    for k = 1:count
        [~, jacobian, ~, info, evaluation] = ...
            phaseFreeSupport.kktSystem(path(k).unknowns, path(k).epsilon, problem);
        [low, high] = reducedHessianRange(jacobian, nv);
        values(k, :) = [path(k).epsilon, info.cost, info.constraint_norm, ...
                        info.stationarity_norm, evaluation.sigma_min, ...
                        evaluation.sigma_max, evaluation.sigma_abs_max, ...
                        evaluation.sigma_end, ...
                        max(evaluation.nodes.error_norm), low, high];
    end
    history = array2table(values, 'VariableNames', columns);
end

function [low, high] = reducedHessianRange(jacobian, nv)
    % Extreme eigenvalues of the Hessian on the constraint null space.
    jacobian = full(jacobian);
    H = jacobian(1:nv, 1:nv);
    A = jacobian(nv + 1:end, 1:nv);
    N = null(A);
    values = eig((N' * H * N + (N' * H * N)') / 2);
    low = min(values);
    high = max(values);
end

function list = namedArguments(settings)
    names = fieldnames(settings);
    list = cell(1, 2 * numel(names));
    for k = 1:numel(names)
        list{2 * k - 1} = names{k};
        list{2 * k} = settings.(names{k});
    end
end
