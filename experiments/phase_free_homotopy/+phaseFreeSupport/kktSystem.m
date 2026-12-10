% Copyright (c) 2026 Andrew Binder

function [residual, jacobian, d_epsilon, info, evaluation] = ...
        kktSystem(unknowns, epsilon, problem)
    % KKTSYSTEM Phase-free KKT residual, its Jacobian and epsilon partial.
    %   [residual, jacobian, d_epsilon, info, evaluation] =
    %   phaseFreeSupport.kktSystem(unknowns, epsilon, problem) evaluates
    %   eq:pfe-kkt, [grad_Z J + Dc' gamma + Dp' beta; c; p], for unknowns =
    %   [x_1..x_n (6n); d (nq); gamma (6(n-1)); beta (k)], where p are the
    %   optional start pins P (L(tau_1) x_1 - h(theta_0)) = 0 of
    %   eq:pff-mode-pins (k-by-6 problem.start_pins, possibly empty).
    %   problem has setup, metric_fn, m_sigma, start_pins, hdd_mode
    %   ('exact' or 'gauss_newton') and optionally ode, the segment integration
    %   tolerances (default setup.options.ode). The Jacobian is the sparse KKT matrix
    %   [H, A'; A, 0] with A = [Dc; Dp] and H = [Hxx, Hxd; Hxd', Hdd]
    %   (Gauss-Newton Hxx, exact Hxd; Hdd per hdd_mode); it omits the
    %   constraint Hessian gamma' d2c, as coa.shooting.kktResidual does.
    %   With problem.hxx_mode = 'finite_difference' (step problem.hxx_step)
    %   Hxx is instead the exact Lagrangian block d(gx + Dc' gamma)/dx by
    %   central differences, which includes both dropped terms.
    %   d_epsilon is [gex; ged; dc/deps; 0] (eq:pff-epsilon), dropping the
    %   epsilon derivative of Dc' gamma. info has cost, constraint_norm,
    %   stationarity_norm, sigma_min, sigma_max (signed range) and
    %   sigma_abs_max; evaluation is the
    %   phaseFreeSupport.evaluateCost result.
    %   (docs/derivations/phase_free_homotopy_euclidean.tex)
    arguments
        unknowns (:, 1) double {mustBeReal, mustBeFinite}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        problem (1, 1) struct
    end

    setup = problem.setup;
    [states, phase, gamma, beta] = phaseFreeSupport.splitUnknowns(setup, unknowns, ...
                                                                  problem.start_pins);
    ode = setup.options.ode;
    if isfield(problem, 'ode')
        ode = problem.ode;
    end
    evaluation = phaseFreeSupport.evaluateCost(setup, states, phase, epsilon, ...
                                               'metric_fn', problem.metric_fn, ...
                                               'm_sigma', problem.m_sigma, 'ode', ode);
    nx = 6 * setup.n;
    nd = numel(phase);
    [pin_value, pin_jacobian] = startPins(setup, states, problem.start_pins);
    A = [evaluation.Dc, sparse(size(evaluation.Dc, 1), nd); pin_jacobian];
    gradient = [evaluation.gx; evaluation.gd];
    stationarity = gradient + A' * [gamma; beta];
    constraints = [evaluation.c; pin_value];
    residual = [stationarity; constraints];

    if strcmp(problem.hdd_mode, 'exact')
        Hdd = evaluation.Hdd;
    else
        Hdd = evaluation.Hdd_gn;
    end
    Hxx = evaluation.Hxx;
    if nargout > 1 && isfield(problem, 'hxx_mode') && ...
       strcmp(problem.hxx_mode, 'finite_difference')
        Hxx = lagrangianHxx(setup, states, phase, epsilon, gamma, problem);
    end
    H = [Hxx, evaluation.Hxd; evaluation.Hxd', Hdd];
    H = sparse((H + H') / 2);
    jacobian = [H, A'; A, sparse(size(A, 1), size(A, 1))];
    d_epsilon = [evaluation.gex; evaluation.ged; evaluation.dc_deps; ...
                 zeros(numel(pin_value), 1)];

    info = struct('cost', evaluation.J, 'constraint_norm', norm(constraints, Inf), ...
                  'stationarity_norm', norm(stationarity, Inf), ...
                  'sigma_min', evaluation.sigma_min, ...
                  'sigma_max', evaluation.sigma_max, ...
                  'sigma_abs_max', evaluation.sigma_abs_max, 'variable_count', nx + nd);
end

function hxx = lagrangianHxx(setup, states, phase, epsilon, gamma, problem)
    % Exact state block of the Lagrangian Hessian, d(gx + Dc' gamma)/dx, by
    % central differences. It is block diagonal by segment (gx and Dc' gamma
    % at x_i depend only on x_i), so perturbing component j of every segment
    % at once gives column j of every block: 12 cost evaluations. It adds the
    % second-order flow terms Gauss-Newton drops and the constraint Hessian.
    n = setup.n;
    step = problem.hxx_step;
    columns = zeros(6 * n, 6);
    for j = 1:6
        offset = zeros(6 * n, 1);
        offset(j:6:end) = step;
        plus = lagrangianGradient(setup, states + offset, phase, epsilon, gamma, ...
                                  problem);
        minus = lagrangianGradient(setup, states - offset, phase, epsilon, gamma, ...
                                   problem);
        columns(:, j) = (plus - minus) / (2 * step);
    end
    blocks = cell(n, 1);
    for i = 1:n
        blocks{i} = columns(6 * i - 5:6 * i, :);
    end
    hxx = sparse(blkdiag(blocks{:}));
end

function value = lagrangianGradient(setup, states, phase, epsilon, gamma, problem)
    result = phaseFreeSupport.evaluateCost(setup, states, phase, epsilon, ...
                                           'metric_fn', problem.metric_fn, ...
                                           'm_sigma', problem.m_sigma);
    value = result.gx + result.Dc' * gamma;
end

function [value, jacobian] = startPins(setup, states, pins)
    % P (L(tau_1) x_1 - h(theta_0)), linear in x_1 (eq:pff-mode-pins).
    nx = 6 * setup.n;
    nd = setup.n * setup.q;
    if isempty(pins)
        value = zeros(0, 1);
        jacobian = sparse(0, nx + nd);
        return
    end
    rate = setup.mesh_rate(1);
    scale = diag([1, 1, 1, [1, 1, 1] / rate]);
    reference = phaseFreeSupport.fourierEval(setup.fit, setup.theta0);
    value = pins * (scale * states(1:6) - reference);
    jacobian = sparse(size(pins, 1), nx + nd);
    jacobian(:, 1:6) = pins * scale;
end
