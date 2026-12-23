% Copyright (c) 2026 Andrew Binder

function settings = scenarioSettings()
    % SCENARIOSETTINGS Filter scenarios, most far from the default one.
    %   settings = testInputs.scenarioSettings() returns a struct with one
    %   field per scenario, each a cell list of name-value arguments for
    %   coa.sim.ScenarioConfig, for use as a test parameter.
    base = coa.sim.ScenarioConfig();
    scaled = @(factor) structfun(@(sigma) factor * sigma, base.initial_sigma, ...
                                 'UniformOutput', false);
    known_tether = base.initial_sigma;
    known_tether.relative_position = 0;
    known_tether.relative_velocity = 0;
    known_payload = base.initial_sigma;
    known_payload.payload_position = 0;
    known_payload.payload_velocity = 0;

    settings.default_scenario = {};
    settings.long_tether = {'tether_length_km', 1000, 'spin_rate', base.spin_rate / 4};
    settings.short_reversed_tether = {'tether_length_km', 20, ...
                                      'spin_rate', -4 * base.spin_rate};
    settings.uneven_masses_reeling_out = {'mass_2_fraction', 0.1, ...
                                          'tether_length_rate', 1e-3};
    settings.small_sigmas = {'initial_sigma', scaled(1e-3)};
    settings.large_sigmas = {'initial_sigma', scaled(5)};
    settings.zero_relative_sigmas = {'initial_sigma', known_tether};
    settings.zero_payload_sigmas = {'initial_sigma', known_payload};
    settings.all_sigmas_zero = {'initial_sigma', scaled(0)};
    settings.one_sensor_group = {'measurement_count', 2, 'measurement_sensors', ...
                                 base.measurement_sensors(1)};
    settings.half_day = {'duration_s', 12 * coa.util.secondsPerHour(), ...
                         'measurement_count', 24};
    settings.one_late_update = {'measurement_times', ...
                                3.5 * coa.util.secondsPerHour() / base.time_scale};
end
