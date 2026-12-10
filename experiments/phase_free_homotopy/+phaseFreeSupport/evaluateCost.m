% Copyright (c) 2026 Andrew Binder

function result = evaluateCost(setup, states, phase, epsilon, options)
    % EVALUATECOST Phase-free cost, gradient, Hessian blocks and continuity.
    %   result = phaseFreeSupport.evaluateCost(setup, states, phase, epsilon,
    %   Name=Value) evaluates J of eq:pfe-cost for the 6n-by-1 segment start
    %   states [x_1; ...; x_n] (pulsating, solver units) and the nq-by-1 LGL
    %   node values d of delta (anchor delta(tau_1) = 0 eliminated), by
    %   Gauss-Legendre quadrature over each segment of setup (buildSetup).
    %   The state, transition matrix and epsilon sensitivity at the nodes come
    %   from one dense integration per segment of the 48-row augmented
    %   homotopy dynamics (coa.shooting.homotopyDynamics).
    %   Name-value options: metric_fn ([W, W_p, W_pp] = metric_fn(theta),
    %   default setup.metric_fn), m_sigma (default setup.m_sigma) and ode
    %   (default setup.options.ode).
    %   The general phase-dependent-metric formulas are used, so a constant
    %   metric reduces them to the Euclidean ones:
    %     J, gx, gd, ge          eq:pfe-cost, eq:pff-gradient (ge = dJ/deps)
    %     Hxx                    Gauss-Newton state block, eq:pff-hessian
    %     Hxd, Hdd               exact mixed and phase blocks, eq:pff-hessian
    %     Hdd_gn                 phase block with q_thth = h'' W h'
    %     gex, ged               eq:pff-epsilon (gex Gauss-Newton, ged exact)
    %   and the continuity constraints of eq:pfe-constraints: c (6(n-1)-by-1),
    %   sparse Dc (6(n-1)-by-6n, zero in d) and dc_deps. Diagnostics: per-node
    %   time, theta, delta, sigma, |S|, S'WS and position in result.nodes; sigma_min,
    %   sigma_max (of |sigma|), sigma_end (at tau_1 + T), final_states (6-by-n
    %   segment end states).
    %   (docs/derivations/phase_free_homotopy_euclidean.tex,
    %   docs/derivations/phase_free_homotopy_floquet.tex)
    arguments
        setup (1, 1) struct
        states (:, 1) double {mustBeReal, mustBeFinite}
        phase (:, 1) double {mustBeReal, mustBeFinite}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        options.metric_fn (1, 1) function_handle = setup.metric_fn
        options.m_sigma (1, 1) double {mustBeReal, mustBeFinite, mustBePositive} = ...
            setup.m_sigma
        options.ode (1, 1) struct = setup.options.ode
    end

    n = setup.n;
    q = setup.q;
    if numel(states) ~= 6 * n || numel(phase) ~= n * q
        error('phaseFreeSupport:evaluateCost:InvalidSize', ...
              'Expected %d states and %d phase nodes.', 6 * n, n * q);
    end
    metric_fn = options.metric_fn;
    m_sigma = options.m_sigma;
    nodes_all = [0; phase];
    nx = 6 * n;
    ng = n * q + 1;

    % Dense augmented propagation of every segment (state, STM, eps sensitivity).
    dense = cell(n, 1);
    segments = setup.segments;
    if setup.options.use_parallel
        parameters = setup.parameters;
        ode = options.ode;
        mesh = setup.mesh;
        parfor i = 1:n
            dense{i} = propagateNodes(mesh(i), mesh(i + 1), segments(i).t, ...
                                      states(6 * i - 5:6 * i), epsilon, ...
                                      parameters, ode);
        end
    else
        for i = 1:n
            dense{i} = propagateNodes(setup.mesh(i), setup.mesh(i + 1), ...
                                      segments(i).t, states(6 * i - 5:6 * i), ...
                                      epsilon, setup.parameters, options.ode);
        end
    end

    J = 0;
    gx = zeros(nx, 1);
    gd = zeros(ng, 1);
    ge = 0;
    Hxx = zeros(nx);
    Hxd = zeros(nx, ng);
    Hdd = zeros(ng);
    Hdd_gn = zeros(ng);
    gex = zeros(nx, 1);
    ged = zeros(ng, 1);
    count = numel(segments(1).t);
    node_t = zeros(1, n * count);
    node_theta = node_t;
    node_delta = node_t;
    node_sigma = node_t;
    node_error = node_t;
    node_weighted = node_t;
    node_position = zeros(3, n * count);
    final_states = zeros(6, n);
    final_stm = zeros(6, 6, n);
    final_sensitivity = zeros(6, n);
    for i = 1:n
        rows = 6 * i - 5:6 * i;
        segment = segments(i);
        local = segment.local;
        Y = dense{i};
        final_states(:, i) = Y(1:6, end);
        final_stm(:, :, i) = reshape(Y(7:42, end), 6, 6);
        final_sensitivity(:, i) = Y(43:48, end);

        delta = nodes_all(local)' * segment.psi;
        ddelta = nodes_all(local)' * segment.dpsi;
        theta = setup.theta0 + segment.lambda + delta;
        [h, h_p, h_pp] = phaseFreeSupport.fourierEval(setup.fit, theta);
        sigma = ddelta ./ segment.rate;
        for k = 1:count
            w = segment.w(k);
            rate = segment.rate(k);
            scale = [1; 1; 1; 1 / rate; 1 / rate; 1 / rate];
            B = scale .* reshape(Y(7:42, k), 6, 6);
            b = scale .* Y(43:48, k);
            S = scale .* Y(1:6, k) - h(:, k);
            [W, W_p, W_pp] = metric_fn(theta(k));
            hp = h_p(:, k);
            psi = segment.psi(:, k);
            dpsi = segment.dpsi(:, k);

            % First and second theta-derivatives of S'WS/2 at fixed state
            % (eq:pff-theta, eq:pff-q-second).
            WS = W * S;
            Whp = W * hp;
            q1 = -hp' * WS + 0.5 * S' * W_p * S;
            q2 = hp' * Whp - h_pp(:, k)' * WS - 2 * hp' * (W_p * S) + ...
                 0.5 * S' * W_pp * S;

            J = J + w * (m_sigma * sigma(k)^2 + S' * WS) / 2;
            gx(rows) = gx(rows) + w * (B' * WS);
            gd(local) = gd(local) + w * (m_sigma * sigma(k) * dpsi / rate + psi * q1);
            ge = ge + w * (WS' * b);
            BW = B' * W;
            Hxx(rows, rows) = Hxx(rows, rows) + w * (BW * B);
            Hxd(rows, local) = Hxd(rows, local) + w * (B' * (W_p * S) - BW * hp) * psi';
            base = w * m_sigma * (dpsi * dpsi') / rate^2;
            Hdd(local, local) = Hdd(local, local) + base + w * q2 * (psi * psi');
            Hdd_gn(local, local) = Hdd_gn(local, local) + base + ...
                w * (hp' * Whp) * (psi * psi');
            gex(rows) = gex(rows) + w * (BW * b);
            ged(local) = ged(local) + w * psi * (S' * W_p * b - Whp' * b);

            index = (i - 1) * count + k;
            node_t(index) = segment.t(k);
            node_theta(index) = theta(k);
            node_delta(index) = delta(k);
            node_sigma(index) = sigma(k);
            node_error(index) = norm(S);
            node_weighted(index) = S' * WS;
            node_position(:, index) = Y(1:3, k);
        end
    end

    % The first phase node is the anchor delta(tau_1) = 0 (D5).
    keep = 2:ng;
    result.J = J;
    result.gx = gx;
    result.gd = gd(keep);
    result.ge = ge;
    result.Hxx = Hxx;
    result.Hxd = Hxd(:, keep);
    result.Hdd = Hdd(keep, keep);
    result.Hdd_gn = Hdd_gn(keep, keep);
    result.gex = gex;
    result.ged = ged(keep);

    % Continuity c_i = x_f,i - x_i+1 (eq:pfe-constraints); the last segment is free.
    m = 6 * (n - 1);
    c = zeros(m, 1);
    dc_deps = zeros(m, 1);
    Dc = sparse(m, nx);
    for i = 1:n - 1
        rows = 6 * i - 5:6 * i;
        c(rows) = final_states(:, i) - states(6 * i + 1:6 * i + 6);
        dc_deps(rows) = final_sensitivity(:, i);
        Dc(rows, rows) = final_stm(:, :, i); %#ok<SPRIX> small, built once
        Dc(rows, rows + 6) = -speye(6); %#ok<SPRIX>
    end
    result.c = c;
    result.Dc = Dc;
    result.dc_deps = dc_deps;
    result.final_states = final_states;
    result.sigma_min = min(node_sigma);
    result.sigma_max = max(abs(node_sigma));
    result.sigma_end = (nodes_all(segments(end).local)' * setup.end_dpsi) / ...
                       rateAt(setup.mesh(end), setup.parameters);
    result.nodes = struct('t', node_t, 'theta', node_theta, 'delta', node_delta, ...
                          'sigma', node_sigma, 'error_norm', node_error, ...
                          'weighted_error', node_weighted, ...
                          'position', node_position);
end

function values = propagateNodes(start_time, end_time, times, state, epsilon, ...
                                 parameters, ode)
    % Augmented state [x; Phi(:); w_eps] at the quadrature nodes and the end.
    initial = [state; reshape(eye(6), [], 1); zeros(6, 1)];
    rhs = @(t, y) augmentedDerivative(t, y, epsilon, parameters);
    [~, values] = ode113(rhs, [start_time, times, end_time], initial, ode);
    values = values(2:end, :)';
    if size(values, 2) ~= numel(times) + 1
        error('phaseFreeSupport:evaluateCost:IntegrationFailed', ...
              'Segment integration from %.6g stopped early.', start_time);
    end
end

function derivative = augmentedDerivative(time, augmented, epsilon, parameters)
    % eq:hh-variational: dPhi/dt = A Phi, dw/dt = A w + df/deps.
    [flow, jacobian, d_depsilon] = ...
        coa.shooting.homotopyDynamics(time, augmented(1:6), epsilon, parameters);
    derivative = [flow; reshape(jacobian * reshape(augmented(7:42), 6, 6), [], 1); ...
                  jacobian * augmented(43:48) + d_depsilon];
end

function rate = rateAt(time, parameters)
    frame = coa.frame.scales(time, parameters);
    rate = frame.rate;
end
