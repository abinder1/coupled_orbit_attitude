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
    problem.rate_scale = 1e-3 * config.time_scale / config.length_scale;
    problem.accel_scale = 1e3 * config.length_scale / config.time_scale^2;
    problem.length_error = config.initial_length_error_km / config.length_scale;
    problem.rate_error = config.initial_length_rate_error_mps * problem.rate_scale;

    problem.omega_n = config.frequency_ratio * problem.spin_rate;
end
