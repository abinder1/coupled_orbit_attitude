% Copyright (c) 2026 Andrew Binder

function [parameters, config] = syntheticScenarioInputs()
    % SYNTHETICSCENARIOINPUTS Short synthetic scenario for coa.sim tests.
    % Extends syntheticEphemerisInputs with the scenario fields coa.sim reads.
    [parameters, config] = syntheticEphemerisInputs();
    config.ephemeris_parameters = parameters;
    config.length_scale = 384400;
    config.time_scale = 375190.258892627;
    config.tether_length_km = 200;
    config.spin_rate = 2 * pi / (55 * 60);
    config.tether_direction = [1; 2; 3] / sqrt(14);
    config.halo_state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
    config.duration_s = 0.003 * config.time_scale;
    config.spring_damper.initial_length = config.tether_length_km / config.length_scale;
    config.initial_sigma = struct('com_position', 100, 'com_velocity', 1, ...
                                  'relative_position', 0.01, ...
                                  'relative_velocity', 0.1, ...
                                  'payload_position', 100, ...
                                  'payload_velocity', 1);
end
