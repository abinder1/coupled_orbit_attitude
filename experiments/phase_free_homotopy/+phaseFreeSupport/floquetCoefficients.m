% Copyright (c) 2026 Andrew Binder

function out = floquetCoefficients(setup, basis, states, phase, epsilon, options)
    % FLOQUETCOEFFICIENTS Floquet coordinates c = Z(theta) S along a solution.
    %   out = phaseFreeSupport.floquetCoefficients(setup, basis, states,
    %   phase, epsilon) propagates the 6n-by-1 segment start states at
    %   homotopy parameter epsilon over every segment of setup
    %   (phaseFreeSupport.buildSetup), evaluates the reference phase
    %   theta = theta0 + lambda + delta from the nq-by-1 phase nodes, the
    %   scaled error S = L x - h(theta) (eq:pfe-error), and its Floquet
    %   coordinates c = Z(theta) S (eq:pff-metric) at the quadrature nodes,
    %   the same points the cost is integrated on.
    %   out fields (1-by-K or 6-by-K): t, theta, delta, S, c, error_norm.
    %   out = phaseFreeSupport.floquetCoefficients(..., ode=odeset(...))
    %   overrides the default RelTol = AbsTol = 1e-12.
    %   (docs/derivations/phase_free_homotopy_floquet.tex)
    arguments
        setup (1, 1) struct
        basis (1, 1) struct
        states (:, 1) double
        phase (:, 1) double
        epsilon (1, 1) double
        options.ode (1, 1) struct = odeset('RelTol', 1e-12, 'AbsTol', 1e-12)
    end
    nodes_all = [0; phase];
    out = struct('t', [], 'theta', [], 'delta', [], 'S', [], 'c', [], ...
                 'error_norm', []);
    for i = 1:setup.n
        segment = setup.segments(i);
        rhs = @(t, x) coa.shooting.homotopyDynamics(t, x, epsilon, setup.parameters);
        [~, X] = ode113(rhs, [setup.mesh(i), segment.t, setup.mesh(i + 1)], ...
                        states(6 * i - 5:6 * i), options.ode);
        X = X(2:end - 1, :)';
        delta = nodes_all(segment.local)' * segment.psi;
        theta = setup.theta0 + segment.lambda + delta;
        h = phaseFreeSupport.fourierEval(setup.fit, theta);
        count = numel(theta);
        scale = [ones(3, count); repmat(1 ./ segment.rate(:)', 3, 1)];
        S = scale .* X - h;
        z = phaseFreeSupport.fourierEval(basis.zfit, theta);
        c = zeros(6, count);
        for k = 1:count
            c(:, k) = reshape(z(:, k), 6, 6) * S(:, k);
        end
        out.t = [out.t, segment.t(:)'];
        out.theta = [out.theta, theta];
        out.delta = [out.delta, delta];
        out.S = [out.S, S];
        out.c = [out.c, c];
        out.error_norm = [out.error_norm, vecnorm(S)];
    end
end
