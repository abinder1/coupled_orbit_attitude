% Copyright (c) 2026 Andrew Binder

function setup = buildSetup(options)
    % BUILDSETUP Load DE440 and build the phase-free homotopy problem.
    %   setup = phaseFreeSupport.buildSetup(options) loads DE440, corrects
    %   the CR3BP halo with the DE440 mass ratio, fits it by a Fourier series
    %   (eq:pfe-fourier), finds the requested lunar perigee (tau_1), integrates
    %   the Kepler time lambda (eq:pfe-kepler-time) to fix the duration T,
    %   builds the fixed uniform mesh with its LGL phase basis and
    %   Gauss-Legendre quadrature (eq:pfe-variables), and the closed-form
    %   start point (eq:pfe-start). options is a struct; missing fields come
    %   from phaseFreeSupport.defaultOptions.
    %   setup fields: options, parameters, mu, halo, period (P_K), fit,
    %   fit_check, perigee_et, tau1, duration (T), n (segments), q (degree),
    %   mesh (1-by-n+1 epochs), mesh_rate, mesh_lambda, lobatto, segments
    %   (per-segment node data: t, w, rate, lambda, psi, dpsi, local),
    %   end_dpsi, theta0, metric_fn, m_sigma, start_states (6n-by-1),
    %   start_phase (nq-by-1 zeros) and kepler_stiffness (orbit mean of
    %   h'' W h'). Lambda is measured from tau_1, so lambda(tau_1) = 0.
    %   (docs/derivations/phase_free_homotopy_euclidean.tex)
    arguments
        options (1, 1) struct = phaseFreeSupport.defaultOptions()
    end

    defaults = phaseFreeSupport.defaultOptions();
    names = fieldnames(defaults);
    for k = 1:numel(names)
        if ~isfield(options, names{k})
            options.(names{k}) = defaults.(names{k});
        end
    end
    root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
    addpath(fullfile(root, 'experiments', 'ephemeris_halo'));

    % DE440, mass ratio and corrected halo, as in the fixed-phase experiment.
    data = emframe.de440.load(string(options.config_path));
    force = emframe.makeForceModel(emframe.de440.constants(data));
    mu = force.moon_gm / (force.earth_gm + force.moon_gm);
    [halo, period, halo_info] = coa.orbit.correctHalo(options.halo_state, ...
                                                      options.period_guess, mu);

    % Fourier reference and its consistency checks (Section fourier).
    [fit, fit_check] = fitHalo(halo, period, mu, options.fourier_samples);

    % First lunar perigee after the search start.
    prepare = @ephemerisHaloSupport.prepareEpochParameters;
    [search_parameters, search_start] = ...
        prepare(data, options.search_start_et, options.search_days * 86400, options);
    search_end = search_start + options.search_days * 86400 / options.time_scale;
    perigees = coa.frame.lunarApsides(search_parameters, [search_start, search_end]);
    if numel(perigees) < options.perigee_index
        error('phaseFreeSupport:buildSetup:NoPerigee', ...
              'The search window has fewer perigees than perigee_index.');
    end
    search_scales = search_parameters.ephemeris.scales;
    perigee_et = search_scales.origin_et + ...
                 perigees(options.perigee_index) * search_scales.time;

    % Dynamics around the run; the span is generous so T can be found.
    guess = 1.5 * max(options.revolutions * period, 1);
    if ~isempty(options.duration)
        guess = 1.5 * options.duration;
    end
    [parameters, tau1] = prepare(data, perigee_et, guess * options.time_scale, ...
                                 options);

    % Kepler time from tau_1; T spans the requested revolutions of lambda.
    rate_fn = @(t) rateAt(t, parameters);
    ode = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
    if isempty(options.duration)
        target = options.revolutions * period;
        ode = odeset(ode, 'Events', @(t, lam) keplerEvent(lam, target));
        kepler = ode113(@(t, lam) rate_fn(t), [tau1, tau1 + guess], 0, ode);
        if isempty(kepler.xe)
            error('phaseFreeSupport:buildSetup:ShortWindow', ...
                  'The Kepler time did not reach the requested revolutions.');
        end
        duration = kepler.xe(1) - tau1;
    else
        duration = options.duration;
        kepler = ode113(@(t, lam) rate_fn(t), [tau1, tau1 + 1.01 * duration], 0, ode);
    end

    % Fixed uniform mesh, LGL phase basis and Gauss-Legendre quadrature.
    n = max(1, round(options.segments_per_revolution * ...
                     deval(kepler, tau1 + duration) / period));
    q = options.phase_degree;
    mesh = tau1 + duration * (0:n) / n;
    [gauss_nodes, gauss_weights, lobatto] = ...
        phaseFreeSupport.quadratureRules(options.quadrature_nodes, q);
    [psi, dpsi] = phaseFreeSupport.lagrangeBasis(lobatto, gauss_nodes');
    [~, end_dpsi] = phaseFreeSupport.lagrangeBasis(lobatto, 1);
    segments = repmat(struct('t', [], 'w', [], 'rate', [], 'lambda', [], ...
                             'psi', [], 'dpsi', [], 'local', [], 'len', []), n, 1);
    for i = 1:n
        len = mesh(i + 1) - mesh(i);
        t = mesh(i) + len * (gauss_nodes' + 1) / 2;
        segments(i).t = t;
        segments(i).w = gauss_weights' * len / 2 / duration;
        segments(i).rate = arrayfun(rate_fn, t);
        segments(i).lambda = deval(kepler, t);
        segments(i).psi = psi;
        segments(i).dpsi = dpsi * 2 / len;
        segments(i).local = (i - 1) * q + (1:q + 1);
        segments(i).len = len;
    end

    setup.options = options;
    setup.parameters = parameters;
    setup.mu = mu;
    setup.halo = halo;
    setup.period = period;
    setup.halo_info = halo_info;
    setup.fit = fit;
    setup.fit_check = fit_check;
    setup.perigee_et = perigee_et;
    setup.tau1 = tau1;
    setup.duration = duration;
    setup.n = n;
    setup.q = q;
    setup.mesh = mesh;
    setup.mesh_rate = arrayfun(rate_fn, mesh);
    setup.mesh_lambda = deval(kepler, mesh);
    setup.lobatto = lobatto;
    setup.segments = segments;
    setup.end_dpsi = end_dpsi * 2 / segments(end).len;
    setup.theta0 = options.theta0;
    setup.metric_fn = phaseFreeSupport.euclideanMetric(options.weights);

    % Orbit-mean phase stiffness k = h'' W h' and the rate weight (eq:pfe-slip):
    % closure time sqrt(m_sigma / k) / nbar = slip_fraction * T.
    grid = (0:255) * period / 256;
    [~, h_prime] = phaseFreeSupport.fourierEval(fit, grid);
    weights = (options.weights + options.weights') / 2;
    setup.kepler_stiffness = mean(sum(h_prime .* (weights * h_prime), 1));
    mean_rate = setup.mesh_lambda(end) / duration;
    setup.mean_rate = mean_rate;
    if isempty(options.m_sigma)
        setup.m_sigma = setup.kepler_stiffness * ...
                        (options.slip_fraction * duration * mean_rate)^2;
    else
        setup.m_sigma = options.m_sigma;
    end

    % Closed-form start (eq:pfe-start): x_i = L(tau_i)^-1 h(theta_0 + lambda_i).
    states = zeros(6, n);
    references = phaseFreeSupport.fourierEval(fit, ...
                                              setup.theta0 + setup.mesh_lambda(1:n));
    for i = 1:n
        states(:, i) = [references(1:3, i); setup.mesh_rate(i) * references(4:6, i)];
    end
    setup.start_states = states(:);
    setup.start_phase = zeros(n * q, 1);
end

function [value, terminal, direction] = keplerEvent(lambda, target)
    % Not terminal: the solution must cover tau_1 + T, which rounding can put
    % just past a terminal event (deval then fails, seen at 12 revolutions).
    value = lambda - target;
    terminal = 0;
    direction = 1;
end

function rate = rateAt(time, parameters)
    frame = coa.frame.scales(time, parameters);
    rate = frame.rate;
end

function [fit, check] = fitHalo(halo, period, mu, count)
    % Fit the propagated halo and measure the fit and vector-field errors.
    f_c = @(x) [x(4:6); coa.orbit.cr3bp(x, mu)];
    ode = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
    orbit = ode113(@(t, x) f_c(x), [0, period], halo, ode);
    fit = phaseFreeSupport.fourierFit(deval(orbit, (0:count - 1) * period / count), ...
                                      period);
    grid = ((0:4 * count - 1) + 0.37) * period / (4 * count);
    [value, derivative] = phaseFreeSupport.fourierEval(fit, grid);
    field = zeros(size(value));
    for k = 1:numel(grid)
        field(:, k) = f_c(value(:, k));
    end
    check.state_error = max(vecnorm(value - deval(orbit, grid)));
    check.field_error = max(vecnorm(derivative - field));
    check.closure = norm(orbit.y(:, end) - halo, Inf);
    check.harmonics = size(fit.A, 2);
end
