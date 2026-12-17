% Copyright (c) 2026 Andrew Binder

function problem = makeProblem(config)
    % MAKEPROBLEM Nondimensional constants shared by every integration.
    %   problem = tetherDynamicsSupport.springDamper.makeProblem(config) takes
    %   config from demoConfig.
    problem.eta = config.mass_2_fraction;
    problem.length = config.tether_length_km / config.length_scale;
    problem.accel_fn = @(~, x) coa.orbit.cr3bp(x, config.mu);
    problem.spin_rate = config.spin_rate * config.time_scale;

    % Conversions: m/s to nondimensional speed, and nondimensional
    % acceleration to m/s^2.
    m_per_km = coa.util.metersPerKilometer();
    problem.rate_scale = config.time_scale / (m_per_km * config.length_scale);
    problem.accel_scale = m_per_km * config.length_scale / config.time_scale^2;
    problem.length_error = config.initial_length_error_km / config.length_scale;
    problem.rate_error = config.initial_length_rate_error_mps * problem.rate_scale;

    % Natural frequency of the critically damped error: nondimensional for
    % the integration, and in 1/s for the theory curve and the report.
    problem.omega_n = config.frequency_ratio * problem.spin_rate;
    problem.omega_n_per_s = problem.omega_n / config.time_scale;
end
