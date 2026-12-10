% Copyright (c) 2026 Andrew Binder

function basis = floquetBasis(state_0, period, mu, options)
    % FLOQUETBASIS Periodic Floquet-Lyapunov basis of a CR3BP halo and its dual.
    %   basis = phaseFreeSupport.floquetBasis(state_0, period, mu) builds the
    %   real Floquet basis of the halo through the corrected 6-by-1 state_0
    %   (nondimensional rotating CR3BP, Kepler time) with the given period and
    %   mass ratio mu:
    %     E(theta) = Phi(theta, 0) V expm(-Lambda theta),  Z = E^-1,
    %   with V in real Jordan form [h'(0), v2, center pair, unstable, stable].
    %   v2 is the generalized eigenvector, orthogonal to h'(0) with unit norm;
    %   the center pair is the real and imaginary part of the eigenvector of
    %   e^{+i nu P}, rotated so they are orthogonal and scaled to unit RMS norm;
    %   the hyperbolic vectors have unit norm. The sign of v2 makes beta >= 0.
    %   Z is stored as a Fourier fit of N equally spaced samples (36 rows,
    %   column-major Z(:)), in the a0/A/B form of phaseFreeSupport.fourierFit.
    %   basis = phaseFreeSupport.floquetBasis(..., Name=Value) sets
    %   num_samples (default 512, even), ode (odeset, default RelTol = AbsTol
    %   = 1e-13) and num_checks (default 64 off-sample check points).
    %
    %   basis fields: state_0, period, mu, monodromy, multipliers (6-by-1),
    %   V, Lambda, beta, nu, mu_u (unstable exponent), mu_s (stable exponent),
    %   zfit, efit, stm (ode113 solution of the halo and its STM), and
    %   diagnostics (kappa_min/max over samples, kappa, jordan_error,
    %   periodicity_error, dual_flow_error, decoupling_error, inverse_error:
    %   max |Z_fit E - I| off the samples, flow_error: |E e1 - h'|).
    %
    %   Implements eq:pff-lambda, eq:pff-basis and eq:pff-dual-flow
    %   (docs/derivations/phase_free_homotopy_floquet.tex).
    arguments
        state_0 (6, 1) double {mustBeReal, mustBeFinite}
        period (1, 1) double {mustBeReal, mustBePositive}
        mu (1, 1) double {mustBeInRange(mu, 0, 1, 'exclusive')}
        options.num_samples (1, 1) double {mustBeInteger, mustBePositive} = 512
        options.ode = odeset('RelTol', 1e-13, 'AbsTol', 1e-13)
        options.num_checks (1, 1) double {mustBeInteger, mustBePositive} = 64
    end
    n_samples = options.num_samples;
    if mod(n_samples, 2) ~= 0
        error('phaseFreeSupport:floquetBasis:OddSamples', ...
              'num_samples must be even.');
    end

    % Halo and its state transition matrix over one period (Kepler time).
    flow = @(y) [crFlow(y(1:6), mu)
                 reshape(crJacobian(y(1:6), mu) * reshape(y(7:42), 6, 6), [], 1)];
    stm = ode113(@(~, y) flow(y), [0, period], ...
                 [state_0; reshape(eye(6), [], 1)], options.ode);
    phi = @(t) reshape(deval(stm, t, 7:42), 6, 6);
    halo = @(t) deval(stm, t, 1:6);
    monodromy = phi(period);

    % Flow direction and generalized eigenvector (eq:pff-lambda): v2 spans
    % ker (M - I)^2 together with h'(0), orthogonal to it, unit norm.
    v1 = crFlow(state_0, mu);
    [~, ~, right] = svd((monodromy - eye(6))^2);
    kernel = right(:, 5:6);
    v2 = kernel * null((kernel' * v1)');
    v2 = v2 - v1 * (v1' * v2) / (v1' * v1);
    v2 = v2 / norm(v2);
    beta_p = v1 \ ((monodromy - eye(6)) * v2);
    if beta_p < 0
        v2 = -v2;
        beta_p = -beta_p;
    end

    % The four remaining multipliers: the two farthest from 1 in log modulus
    % are hyperbolic, the other pair is the center (unit modulus) pair.
    [vectors, values] = eig(monodromy);
    values = diag(values);
    [~, order] = sort(abs(values - 1));
    rest = order(3:6);
    if any(real(values(rest)) < 0 & abs(imag(values(rest))) < 1e-9)
        error('phaseFreeSupport:floquetBasis:NegativeMultiplier', ...
              'A real multiplier is negative; no real logarithm exists.');
    end
    [~, i_u] = max(abs(values(rest)));
    [~, i_s] = min(abs(values(rest)));
    i_u = rest(i_u);
    i_s = rest(i_s);
    center = setdiff(rest, [i_u, i_s]);
    [~, pick] = max(imag(values(center)));
    i_c = center(pick);
    if abs(imag(values(i_c))) < 1e-9 || abs(abs(values(i_c)) - 1) > 1e-6
        error('phaseFreeSupport:floquetBasis:NoCenterPair', ...
              'No unit-modulus complex multiplier pair was found.');
    end
    angle_c = angle(values(i_c));
    [a_vec, b_vec] = orthogonalPair(vectors(:, i_c));
    v_u = real(vectors(:, i_u));
    v_s = real(vectors(:, i_s));
    lambda_u = real(values(i_u));
    lambda_s = real(values(i_s));

    V = [v1, v2, a_vec, b_vec, v_u / norm(v_u), v_s / norm(v_s)];
    beta = beta_p / period;
    nu = angle_c / period;
    mu_u = log(lambda_u) / period;
    mu_s = log(lambda_s) / period;
    Lambda = blkdiag([0, beta; 0, 0], [0, nu; -nu, 0], diag([mu_u, mu_s]));

    % Samples of E and Z over one period starting at theta = 0.
    theta = (0:n_samples - 1) * period / n_samples;
    e_samples = zeros(36, n_samples);
    z_samples = zeros(36, n_samples);
    kappa = zeros(1, n_samples);
    for k = 1:n_samples
        E = phi(theta(k)) * V * expm(-Lambda * theta(k));
        e_samples(:, k) = E(:);
        z_samples(:, k) = reshape(inv(E), [], 1);
        kappa(k) = cond(E);
    end

    basis.state_0 = state_0;
    basis.period = period;
    basis.mu = mu;
    basis.monodromy = monodromy;
    basis.multipliers = [1; 1; values(i_c); conj(values(i_c)); lambda_u; lambda_s];
    basis.V = V;
    basis.Lambda = Lambda;
    basis.beta = beta;
    basis.nu = nu;
    basis.mu_u = mu_u;
    basis.mu_s = mu_s;
    basis.zfit = fitFourier(z_samples, period);
    basis.efit = fitFourier(e_samples, period);
    basis.stm = stm;

    % Diagnostics: exact E off the samples against the fitted Z.
    check = ((0:options.num_checks - 1) + 0.5) * period / options.num_checks;
    inverse_error = 0;
    dual_flow_error = 0;
    decoupling_error = 0;
    flow_error = 0;
    probe = [0.3; -0.7; 0.2; 0.5; -0.1; 0.4];
    e_1 = [1; 0; 0; 0; 0; 0];
    for k = 1:numel(check)
        t = check(k);
        Phi = phi(t);
        E = Phi * V * expm(-Lambda * t);
        Z = reshape(evalFourier(basis.zfit, t), 6, 6);
        hp = crFlow(halo(t), mu);
        inverse_error = max(inverse_error, norm(Z * E - eye(6), 'inf'));
        dual_flow_error = max(dual_flow_error, norm(Z * hp - e_1, 'inf'));
        flow_error = max(flow_error, norm(E(:, 1) - hp, 'inf') / norm(hp, 'inf'));
        modal = expm(Lambda * t) * (V \ probe);
        decoupling_error = max(decoupling_error, ...
                               norm(Z * Phi * probe - modal, 'inf') / ...
                               norm(modal, 'inf'));
    end
    diagnostics.kappa = kappa;
    diagnostics.kappa_min = min(kappa);
    diagnostics.kappa_max = max(kappa);
    diagnostics.jordan_error = norm(V \ monodromy * V - expm(Lambda * period), 'inf');
    diagnostics.periodicity_error = norm(monodromy * V * expm(-Lambda * period) - V, ...
                                         'inf') / norm(V, 'inf');
    diagnostics.inverse_error = inverse_error;
    diagnostics.dual_flow_error = dual_flow_error;
    diagnostics.flow_error = flow_error;
    diagnostics.decoupling_error = decoupling_error;
    diagnostics.symplectic_product = lambda_u * lambda_s;
    basis.diagnostics = diagnostics;
end

function [a_vec, b_vec] = orthogonalPair(vector)
    % Real and imaginary parts of e^{i phase} vector, orthogonal, unit RMS norm.
    a = real(vector);
    b = imag(vector);
    % Rotating by phase p maps (a, b) to (a cos p - b sin p, a sin p + b cos p);
    % their inner product vanishes at tan(2p) = 2 a'b / (|a|^2 - |b|^2).
    p = 0.5 * atan2(2 * (a' * b), (a' * a) - (b' * b));
    a_vec = a * cos(p) - b * sin(p);
    b_vec = a * sin(p) + b * cos(p);
    scale = sqrt(0.5 * (a_vec' * a_vec + b_vec' * b_vec));
    a_vec = a_vec / scale;
    b_vec = b_vec / scale;
end

function derivative = crFlow(state, mu)
    derivative = [state(4:6); coa.orbit.cr3bp(state, mu)];
end

function jacobian = crJacobian(state, mu)
    [~, da_dp, da_dv] = coa.orbit.cr3bp(state, mu);
    jacobian = [zeros(3), eye(3); da_dp, da_dv];
end

function fit = fitFourier(samples, period)
    % Trigonometric interpolant of equally spaced samples over one period.
    n = size(samples, 2);
    coefficients = fft(samples, [], 2) / n;
    harmonics = n / 2 - 1;
    fit.a0 = real(coefficients(:, 1));
    fit.A = 2 * real(coefficients(:, 2:harmonics + 1));
    fit.B = -2 * imag(coefficients(:, 2:harmonics + 1));
    fit.period = period;
end

function value = evalFourier(fit, theta)
    k = (1:size(fit.A, 2))';
    phase = 2 * pi / fit.period * k * theta(:)';
    value = fit.a0 + fit.A * cos(phase) + fit.B * sin(phase);
end
