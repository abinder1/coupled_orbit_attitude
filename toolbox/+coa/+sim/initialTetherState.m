% Copyright (c) 2026 Andrew Binder

function tether_state = initialTetherState(config)
    % INITIALTETHERSTATE Initialize the tether in fixed-scale rotating coordinates.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
    end
    tether_length = config.tether_length_km / config.length_scale;
    spin_rate = config.spin_rate * config.time_scale;
    tether_rate = config.tether_length_rate;
    tether_state = coa.tether.tetherInitialState(config.halo_state, ...
                                                 tether_length, ...
                                                 config.mass_2_fraction, ...
                                                 spin_rate, ...
                                                 tether_rate, ...
                                                 config.tether_direction);
    moon = config.ephemeris_parameters.ephemeris.moon(0);
    [~, frame_rate] = emframe.orbit.earthMoonFrameKinematics(moon);
    separation = tether_state(4:6) - tether_state(1:3);
    correction = cross([0; 0; 1] - frame_rate, separation);
    eta = config.mass_2_fraction;
    tether_state(7:9) = tether_state(7:9) - eta * correction;
    tether_state(10:12) = tether_state(10:12) + (1 - eta) * correction;
end
