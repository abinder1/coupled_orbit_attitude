% Copyright (c) 2026 Andrew Binder
function checkPhaseFreeHomotopy()
    % CHECKPHASEFREEHOMOTOPY Finite-difference check of phase_free_homotopy.tex.
    %   checkPhaseFreeHomotopy() prints one line per check (maximum relative
    %   error, or a ratio for the conditioning estimates). It uses the
    %   Earth-Moon CR3BP halo of the test fixtures, a synthetic Kepler rate
    %   and a synthetic epsilon perturbation, so it needs no DE440 data. The
    %   results are tabulated in Section "Numerical verification" of the
    %   derivation. Runs in about two minutes from any folder.

    % Locate the repository from this file: docs/derivations/validation/.
    repo = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
    addpath(fullfile(repo, 'toolbox'), ...
            fullfile(repo, 'external', 'ephem_integrator', 'toolbox'));
    rng(7);
    mu = 0.01215058560962404;
    config = coa.sim.ScenarioConfig();
    [h0, period] = coa.orbit.correctHalo(config.halo_state, 2.78261469, mu);
    ode = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
    f_c = @(x) [x(4:6); coa.orbit.cr3bp(x, mu)];
    halo = ode113(@(t, x) f_c(x), [0, period], h0, ode);
    fprintf('Halo period P_K = %.6f\n', period);

    %% Fourier reference (eq:pfh-fourier, eq:pfh-fourier-derivatives)
    N = 512;
    samples = deval(halo, (0:N - 1) * period / N);
    C = fft(samples, [], 2) / N;
    K = N / 2 - 1;
    fit.a0 = real(C(:, 1));
    fit.A = 2 * real(C(:, 2:K + 1));
    fit.B = -2 * imag(C(:, 2:K + 1));
    fit.period = period;
    th = period * rand(1, 40);
    [hh, hp, hpp] = fourier(fit, th);
    e = 1e-5;
    [hplus, hpplus] = fourier(fit, th + e);
    [hminus, hpminus] = fourier(fit, th - e);
    report('Fourier h'' vs FD of Fourier h', hp, (hplus - hminus) / (2 * e));
    report('Fourier h'''' vs FD of Fourier h''', hpp, (hpplus - hpminus) / (2 * e));
    report('Fourier fit vs propagated halo (off-sample)', hh, deval(halo, th));
    fh = zeros(6, numel(th));
    for k = 1:numel(th)
        fh(:, k) = f_c(hh(:, k));
    end
    report('Fourier h'' vs f_CR3BP(h) (fit consistency)', hp, fh);

    %% Synthetic Kepler rate and epsilon perturbation
    amp = 0.05;
    om = 1.3;
    prob.nb = @(t) 1 + amp * sin(om * t);
    prob.nbt = @(t) amp * om * cos(om * t);
    prob.lam = @(t) t - amp / om * (cos(om * t) - 1);
    prob.mu = mu;
    prob.fit = fit;
    prob.ode = ode;
    prob.tau1 = 0.4;
    prob.T = 0.8 * period;
    prob.theta0 = 0.3 * period;
    prob.m = 0.7;
    prob.W = diag([1, 2, 1.5, 0.3, 0.5, 0.8]);
    prob = mesh(prob, 3, 3, 24);

    % The exact pulsating CR3BP solution is h at the synchronous phase.
    x1 = unscale(prob, prob.tau1) * fourier(fit, prob.theta0);
    sol = ode113(@(t, x) dynamics(prob, t, x, 0), [prob.tau1, prob.tau1 + prob.T], ...
                 x1, ode);
    ts = linspace(prob.tau1, prob.tau1 + prob.T, 30);
    xs = deval(sol, ts);
    xh = zeros(6, 30);
    for k = 1:30
        xh(:, k) = scale(prob, ts(k)) * xs(:, k);
    end
    report('L x(tau) vs h(theta0 + lambda - lambda1) at eps = 0', xh, ...
           fourier(fit, prob.theta0 + prob.lam(ts) - prob.lam(prob.tau1)));

    %% Gradient and Hessian checks (eq:pfh-gradient, eq:pfh-hessian, eq:pfh-epsilon)
    X0 = startState(prob);
    d0 = zeros(prob.nd, 1);
    R0 = evaluate(prob, X0, d0, 0);
    fprintf('J at the eps = 0 start (fit error only): %.3e\n', R0.J);

    states = X0 + 1e-3 * randn(size(X0));
    d = 1e-2 * randn(prob.nd, 1);
    epsilon = 0.3;
    R = evaluate(prob, states, d, epsilon);
    fprintf('J at the perturbed point: %.3e\n', R.J);
    h = 1e-6;
    gxfd = zeros(size(states));
    for k = 1:numel(states)
        dx = zeros(size(states));
        dx(k) = h;
        gxfd(k) = (evaluate(prob, states + dx, d, epsilon).J - ...
                   evaluate(prob, states - dx, d, epsilon).J) / (2 * h);
    end
    report('grad_x J vs FD of J', R.gx, gxfd);
    gdfd = zeros(size(d));
    for k = 1:numel(d)
        dd = zeros(size(d));
        dd(k) = h;
        gdfd(k) = (evaluate(prob, states, d + dd, epsilon).J - ...
                   evaluate(prob, states, d - dd, epsilon).J) / (2 * h);
    end
    report('dJ/dd vs FD of J', R.gd, gdfd);
    report('dJ/deps vs FD of J', R.ge, ...
           (evaluate(prob, states, d, epsilon + h).J - ...
            evaluate(prob, states, d, epsilon - h).J) / (2 * h));

    h = 1e-5;
    Hdd = zeros(prob.nd);
    Hxd = zeros(numel(states), prob.nd);
    for k = 1:prob.nd
        dd = zeros(size(d));
        dd(k) = h;
        Rp = evaluate(prob, states, d + dd, epsilon);
        Rm = evaluate(prob, states, d - dd, epsilon);
        Hdd(:, k) = (Rp.gd - Rm.gd) / (2 * h);
        Hxd(:, k) = (Rp.gx - Rm.gx) / (2 * h);
    end
    report('H_dd (exact, with h'''' term) vs FD of dJ/dd', R.Hdd, Hdd);
    report('H_xd (exact) vs FD of grad_x J', R.Hxd, Hxd);
    report('H_dd without the h'''' term (Gauss-Newton) vs FD', R.Hdd_gn, Hdd);

    for pt = ["start", "perturbed"]
        if pt == "start"
            Xc = X0;
            dc = d0;
            ec = 0;
        else
            Xc = states;
            dc = d;
            ec = epsilon;
        end
        Rc = evaluate(prob, Xc, dc, ec);
        Hxx = zeros(numel(Xc));
        for k = 1:numel(Xc)
            dx = zeros(size(Xc));
            dx(k) = h;
            Hxx(:, k) = (evaluate(prob, Xc + dx, dc, ec).gx - ...
                         evaluate(prob, Xc - dx, dc, ec).gx) / (2 * h);
        end
        report(sprintf('H_xx Gauss-Newton vs FD at the %s point', pt), Rc.Hxx, Hxx);
        Rp = evaluate(prob, Xc, dc, ec + h);
        Rm = evaluate(prob, Xc, dc, ec - h);
        report(sprintf('d_eps grad_x J (GN) vs FD at the %s point', pt), Rc.gex, ...
               (Rp.gx - Rm.gx) / (2 * h));
        report(sprintf('d_eps dJ/dd (GN) vs FD at the %s point', pt), Rc.ged, ...
               (Rp.gd - Rm.gd) / (2 * h));
    end

    %% Phase-slip estimate (eq:pfh-slip)
    slip = mesh(prob, 16, 4, 16);
    slip.W = eye(6);
    slip.T = 0.25 * period;
    slip = mesh(slip, 16, 4, 16);
    [~, hp0] = fourier(fit, slip.theta0);
    k0 = hp0' * slip.W * hp0;
    for m = [1e-3, 4e-3]
        slip.m = m;
        dtheta = 1e-4;
        Xs = startState(slip, dtheta);
        ds = zeros(slip.nd, 1);
        for it = 1:6
            Rs = evaluate(slip, Xs, ds, 0);
            ds = ds - Rs.Hdd \ Rs.gd;
        end
        Rs = evaluate(slip, Xs, ds, 0);
        J0 = evaluate(slip, startState(slip), zeros(slip.nd, 1), 0).J;
        estimate = sqrt(m * k0) / (2 * slip.nb(slip.tau1) * slip.T) * dtheta^2;
        fprintf(['Phase slip m = %.0e: J = %.4e, estimate %.4e, ratio %.3f ', ...
                 '(closure time %.3f of T)\n'], m, Rs.J - J0, estimate, ...
                (Rs.J - J0) / estimate, sqrt(m / k0) / slip.nb(slip.tau1) / slip.T);
        fprintf('  natural end condition: sigma(end) = %.2e, max |sigma| = %.2e\n', ...
                Rs.sigma_end, Rs.sigma_max);
    end

    %% Floquet basis (eq:pfh-lambda to eq:pfh-floquet-theta)
    fl = floquetChecks(halo, period, f_c, mu, ode);

    %% Stable-mode estimate (Section conditioning)
    stab = prob;
    stab.W = eye(6);
    stab.T = period;
    stab = mesh(stab, 8, 4, 24);
    es = fl.E(stab.theta0) * [0; 0; 0; 0; 0; 1];
    a = 1e-4;
    Xf = zeros(6 * stab.n, 1);
    Xf(1:6) = unscale(stab, stab.tau1) * (fourier(fit, stab.theta0) + a * es);
    for i = 1:stab.n - 1
        segment = ode113(@(t, x) dynamics(stab, t, x, 0), stab.tau(i:i + 1), ...
                         Xf(6 * i - 5:6 * i), ode);
        Xf(6 * i + 1:6 * i + 6) = segment.y(:, end);
    end
    df = zeros(stab.nd, 1);
    for it = 1:4
        Rf = evaluate(stab, Xf, df, 0);
        df = df - Rf.Hdd \ Rf.gd;
    end
    Rf = evaluate(stab, Xf, df, 0);
    mus = -log(fl.ls) / period;
    span = stab.lam(stab.tau1 + stab.T) - stab.lam(stab.tau1);
    estimate = a^2 * (es' * es) * (1 - exp(-2 * mus * span)) / ...
               (4 * mus * stab.nb(stab.tau1) * stab.T);
    fprintf('Stable mode: J = %.4e, estimate %.4e, ratio %.3f\n', Rf.J, estimate, ...
            Rf.J / estimate);
end

function fl = floquetChecks(halo, period, f_c, mu, ode)
    stm = @(t, y) [f_c(y(1:6))
                   reshape(jac(y(1:6), mu) * reshape(y(7:42), 6, 6), [], 1)];
    flow = ode113(stm, [0, period], [halo.y(:, 1); reshape(eye(6), [], 1)], ode);
    Phi = @(t) reshape(deval(flow, t, 7:42), 6, 6);
    M = Phi(period);
    lam = eig(M);
    fprintf('Monodromy multipliers: %s\n', mat2str(lam.', 6));

    v1 = f_c(halo.y(:, 1));
    [~, ~, Vs] = svd((M - eye(6))^2);
    kernel = Vs(:, 5:6);
    v2 = kernel * (kernel' * randn(6, 1));
    v2 = v2 - v1 * (v1' * v2) / (v1' * v1);
    v2 = v2 / norm(v2);
    betaP = v1 \ ((M - eye(6)) * v2);
    report('(M - I) v2 = beta P_K v1 (generalized eigenvector)', ...
           (M - eye(6)) * v2, betaP * v1);

    [Vec, Dg] = eig(M);
    dg = diag(Dg);
    ic = find(abs(abs(dg) - 1) < 1e-6 & imag(dg) > 1e-6, 1);
    iu = find(abs(dg) > 1 + 1e-3 & abs(imag(dg)) < 1e-9);
    is = find(abs(dg) < 1 - 1e-3 & abs(imag(dg)) < 1e-9);
    phi = angle(dg(ic));
    a = real(Vec(:, ic));
    b = imag(Vec(:, ic));
    s = norm([a, b], 'fro');
    eu = Vec(:, iu) / norm(Vec(:, iu));
    es = Vec(:, is) / norm(Vec(:, is));
    lu = real(dg(iu));
    ls = real(dg(is));
    fprintf('Hyperbolic multipliers %.6g, %.6g; product %.12f\n', lu, ls, lu * ls);
    V = [v1, v2, a / s, b / s, eu, es];
    Lam = blkdiag([0, betaP / period; 0, 0], [0, phi / period; -phi / period, 0], ...
                  diag([log(lu), log(ls)]) / period);
    report('V\\M V vs expm(Lambda P_K)', V \ M * V, expm(Lam * period));
    E = @(t) Phi(t) * V * expm(-Lam * t);
    fl.E = E;
    fl.ls = ls;
    report('E(P_K) vs E(0) (periodicity)', E(period), E(0));
    t = 0.37 * period;
    report('e_1(theta) vs h''(theta)', E(t) * [1; 0; 0; 0; 0; 0], f_c(deval(halo, t)));
    report('Z(theta) h''(theta) vs unit e_1', E(t) \ f_c(deval(halo, t)), ...
           [1; 0; 0; 0; 0; 0]);
    kappa = arrayfun(@(u) cond(E(u)), linspace(0, period, 50));
    fprintf('cond(E(theta)) over one period: %.3g to %.3g\n', min(kappa), max(kappa));
    y0 = randn(6, 1);
    report('Z(theta) Phi(theta) y0 vs expm(Lambda theta) Z(0) y0', ...
           E(t) \ (Phi(t) * y0), expm(Lam * t) * (V \ y0));

    D = diag([3, 2, 0.5, 0.5, 10, 0.2]);
    WF = @(u) (inv(E(u)))' * D * inv(E(u));
    hcurve = @(u) deval(halo, u);
    xh = hcurve(t) + 1e-3 * randn(6, 1);
    Fn = @(u) 0.5 * (xh - hcurve(u))' * WF(u) * (xh - hcurve(u));
    e = 1e-5;
    S = xh - hcurve(t);
    WFp = (WF(t + e) - WF(t - e)) / (2 * e);
    c = E(t) \ S;
    report('d/dtheta (S'' W_F S / 2) vs -h''''W_F S + S''W_F''S/2', ...
           (Fn(t + e) - Fn(t - e)) / (2 * e), ...
           -f_c(hcurve(t))' * WF(t) * S + 0.5 * S' * WFp * S);
    report('h''''W_F S vs d_1 c_1', f_c(hcurve(t))' * WF(t) * S, D(1, 1) * c(1));
    report('h''''W_F h'' vs d_1', f_c(hcurve(t))' * WF(t) * f_c(hcurve(t)), D(1, 1));

    % Pointwise limit: with c_1 = 0 at theta*, the Floquet-metric minimizer
    % moves O(s^2) from theta*; the Euclidean nearest point moves O(s).
    r = randn(5, 1);
    y = E(t) * [0; r];
    options = optimset('TolX', 1e-15);
    for s = [1e-3, 1e-4]
        xs = hcurve(t) + s * y;
        tf = fminbnd(@(u) 0.5 * (xs - hcurve(u))' * WF(u) * (xs - hcurve(u)), ...
                     t - 0.01 * period, t + 0.01 * period, options);
        te = fminbnd(@(u) 0.5 * norm(xs - hcurve(u))^2, t - 0.01 * period, ...
                     t + 0.01 * period, options);
        fprintf(['s = %.0e: Floquet minimizer offset %.3e, ', ...
                 'Euclidean nearest-point ', ...
                 'offset %.3e\n'], s, abs(tf - t), abs(te - t));
    end
end

function jacobian = jac(x, mu)
    [~, dp, dv] = coa.orbit.cr3bp(x, mu);
    jacobian = [zeros(3), eye(3); dp, dv];
end

function prob = mesh(prob, n, q, ng)
    % Fixed segment epochs, LGL nodes for delta, GL quadrature.
    prob.n = n;
    prob.q = q;
    prob.tau = prob.tau1 + prob.T * (0:n) / n;
    [prob.gx, prob.gw] = gaussLegendre(ng);
    prob.lgl = lglNodes(q);
    prob.nd = n * q;
end

function states = startState(prob, shift)
    if nargin < 2
        shift = 0;
    end
    states = zeros(6 * prob.n, 1);
    for i = 1:prob.n
        theta = prob.theta0 + shift + prob.lam(prob.tau(i)) - prob.lam(prob.tau1);
        states(6 * i - 5:6 * i) = unscale(prob, prob.tau(i)) * fourier(prob.fit, theta);
    end
end

function result = evaluate(prob, states, d, epsilon)
    n = prob.n;
    nodes = [0; d];
    nx = 6 * n;
    ng = prob.nd + 1;
    result.J = 0;
    result.sigma_max = 0;
    result.gx = zeros(nx, 1);
    gd = zeros(ng, 1);
    result.ge = 0;
    result.Hxx = zeros(nx);
    Hxd = zeros(nx, ng);
    Hdd = zeros(ng);
    Hdd_gn = zeros(ng);
    result.gex = zeros(nx, 1);
    ged = zeros(ng, 1);
    W = prob.W;
    for i = 1:n
        rows = 6 * i - 5:6 * i;
        local = (i - 1) * prob.q + (1:prob.q + 1);
        a = prob.tau(i);
        len = prob.tau(i + 1) - a;
        y0 = [states(rows); reshape(eye(6), [], 1); zeros(6, 1)];
        sol = ode113(@(t, y) augmented(prob, t, y, epsilon), [a, a + len], y0, ...
                     prob.ode);
        tq = a + len * (prob.gx + 1) / 2;
        Y = deval(sol, tq);
        for k = 1:numel(tq)
            t = tq(k);
            wq = prob.gw(k) * len / 2 / prob.T;
            xi = 2 * (t - a) / len - 1;
            [psi, dpsi] = lagrange(prob.lgl, xi);
            dpsi = dpsi * 2 / len;
            delta = psi' * nodes(local);
            ddelta = dpsi' * nodes(local);
            nb = prob.nb(t);
            Lt = scale(prob, t);
            x = Y(1:6, k);
            B = Lt * reshape(Y(7:42, k), 6, 6);
            bb = Lt * Y(43:48, k);
            theta = prob.theta0 + prob.lam(t) - prob.lam(prob.tau1) + delta;
            [hh, hp, hpp] = fourier(prob.fit, theta);
            S = Lt * x - hh;
            sigma = ddelta / nb;
            result.sigma_max = max([abs(sigma), result.sigma_max]);
            result.J = result.J + wq * (prob.m * sigma^2 + S' * W * S) / 2;
            result.gx(rows) = result.gx(rows) + wq * B' * W * S;
            gd(local) = gd(local) + ...
                wq * (prob.m * sigma * dpsi / nb - psi * (hp' * W * S));
            result.ge = result.ge + wq * S' * W * bb;
            result.Hxx(rows, rows) = result.Hxx(rows, rows) + wq * (B' * W * B);
            Hxd(rows, local) = Hxd(rows, local) - wq * (B' * W * hp) * psi';
            base = wq * prob.m * (dpsi * dpsi') / nb^2;
            Hdd(local, local) = Hdd(local, local) + base + ...
                wq * (psi * psi') * (hp' * W * hp - hpp' * W * S);
            Hdd_gn(local, local) = Hdd_gn(local, local) + base + ...
                wq * (psi * psi') * (hp' * W * hp);
            result.gex(rows) = result.gex(rows) + wq * B' * W * bb;
            ged(local) = ged(local) - wq * psi * (hp' * W * bb);
        end
    end
    result.sigma_end = sigma;
    keep = 2:ng;
    result.gd = gd(keep);
    result.Hxd = Hxd(:, keep);
    result.Hdd = Hdd(keep, keep);
    result.Hdd_gn = Hdd_gn(keep, keep);
    result.ged = ged(keep);
end

function dy = augmented(prob, t, y, epsilon)
    x = y(1:6);
    [f, A, g] = dynamics(prob, t, x, epsilon);
    Phi = reshape(y(7:42), 6, 6);
    dy = [f; reshape(A * Phi, [], 1); A * y(43:48) + g];
end

function [f, a_matrix, g] = dynamics(prob, t, x, epsilon)
    % Kepler-rate pulsating CR3BP plus epsilon times a synthetic perturbation.
    nb = prob.nb(t);
    nbt = prob.nbt(t);
    v = x(4:6);
    [acc, dp, du] = coa.orbit.cr3bp([x(1:3); v / nb], prob.mu);
    fCt = [v; nb^2 * acc + nbt / nb * v];
    AC = [zeros(3), eye(3); nb^2 * dp, nb * du + nbt / nb * eye(3)];
    g = [zeros(3, 1); 0.02 * sin(t) * [1; 0.5; 0.2] + 0.01 * x(1:3)];
    Ag = [zeros(3, 6); 0.01 * eye(3), zeros(3)];
    f = fCt + epsilon * g;
    a_matrix = AC + epsilon * Ag;
end

function matrix = scale(prob, t)
    matrix = diag([1, 1, 1, [1, 1, 1] / prob.nb(t)]);
end

function matrix = unscale(prob, t)
    matrix = diag([1, 1, 1, [1, 1, 1] * prob.nb(t)]);
end

function [h, hp, hpp] = fourier(fit, theta)
    K = size(fit.A, 2);
    w = 2 * pi / fit.period;
    k = (1:K)';
    ph = w * k * theta(:)';
    c = cos(ph);
    s = sin(ph);
    h = fit.a0 + fit.A * c + fit.B * s;
    hp = w * ((fit.B .* k') * c - (fit.A .* k') * s);
    hpp = -w^2 * ((fit.A .* (k').^2) * c + (fit.B .* (k').^2) * s);
end

function [x, w] = gaussLegendre(n)
    b = (1:n - 1) ./ sqrt(4 * (1:n - 1).^2 - 1);
    [V, D] = eig(diag(b, 1) + diag(b, -1));
    [x, i] = sort(diag(D));
    w = 2 * V(1, i)'.^2;
end

function x = lglNodes(q)
    % Legendre-Gauss-Lobatto nodes: endpoints and roots of P_q'.
    if q == 1
        x = [-1; 1];
        return
    end
    c = legendreDerivativeRoots(q);
    x = [-1; c; 1];
end

function r = legendreDerivativeRoots(q)
    % Roots of P_q' are the Gauss-Jacobi(1,1) nodes of order q-1.
    m = q - 1;
    k = (1:m - 1)';
    b = sqrt(k .* (k + 2) ./ ((2 * k + 1) .* (2 * k + 3)));
    r = sort(eig(diag(b, 1) + diag(b, -1)));
end

function [psi, dpsi] = lagrange(nodes, xi)
    m = numel(nodes);
    psi = ones(m, 1);
    dpsi = zeros(m, 1);
    for j = 1:m
        others = nodes([1:j - 1, j + 1:m]);
        den = prod(nodes(j) - others);
        psi(j) = prod(xi - others) / den;
        total = 0;
        for l = 1:m - 1
            total = total + prod(xi - others([1:l - 1, l + 1:m - 1]));
        end
        dpsi(j) = total / den;
    end
end

function report(name, a, b)
    err = max(abs(a(:) - b(:))) / max(max(abs(b(:))), eps);
    fprintf('%-58s rel err %.2e\n', name, err);
end
