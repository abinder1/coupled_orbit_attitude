% Copyright (c) 2026 Andrew Binder

function config = scenarioConfig()
    % SCENARIOCONFIG Shared scenario and initialization for the filter examples.
    config.truth_model = "ephemeris";          % "ephemeris" or "cr3bp"
    config.ephemeris_frame = "pulsating";      % "pulsating" or "fixed"
    config.ephemeris_start_et = 850243598.7593319; % 2026-12-11 apogee, ET/TDB [s]
    config.length_scale = 384400;            % Earth-Moon length unit [km]
    config.time_scale = 375190.258892627;     % Earth-Moon time unit [s]
    config.mu = 0.012150585;                  % Moon's mass fraction

    config.tether_length_km = 200;
    config.spin_rate = 2 * pi / (55 * 60);    % Initial inertial rate [rad/s]
    config.mass_2_fraction = 0.5;
    config.tether_length_rate = 0;
    config.tether_direction = [1; 0; 0];
    natural_frequency = config.spin_rate * config.time_scale;
    initial_length = config.tether_length_km / config.length_scale;
    config.spring_damper = struct('initial_length', initial_length, ...
                                  'stiffness', natural_frequency^2, ...
                                  'damping', 2 * natural_frequency);
    config.halo_state = [0.831987145310294; 0; 0.12575552414079; ...
                         0; 0.239887839725451; 0];

    config.duration_s = 4 * 3600;
    config.duration = config.duration_s / config.time_scale;
    config.measurement_count = 6;
    % The final update precedes payload rendezvous by this margin.
    config.final_measurement_margin_min = 30;
    last_measurement_s = config.duration_s - ...
                         60 * config.final_measurement_margin_min;
    update_count = config.measurement_count;
    config.measurement_times = (1:update_count) * ...
                               (last_measurement_s / update_count) / ...
                               config.time_scale;
    config.initial_sigma = struct('com_position', 100, ...       % [km]
                                  'com_velocity', 1, ...          % [m/s]
                                  'relative_position', 10 / 1000, ... % [km]
                                  'relative_velocity', 0.1, ...     % [m/s]
                                  'payload_position', 100, ...    % [km]
                                  'payload_velocity', 1);         % [m/s]
end
