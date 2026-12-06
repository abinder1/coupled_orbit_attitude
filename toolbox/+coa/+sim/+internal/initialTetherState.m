% Copyright (c) 2026 Andrew Binder

function tether_state = initialTetherState(config)
    % INITIALTETHERSTATE Initialize the tether in fixed-scale rotating coordinates.
    %   Implements eq:pf-tether-initial-state (docs/derivations/pulsating_filter.tex).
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
    [positions, velocities] = coa.util.splitState(tether_state);
    correction = cross([0; 0; 1] - frame_rate, positions(:, 2) - positions(:, 1));
    eta = config.mass_2_fraction;
    velocities(:, 1) = velocities(:, 1) - eta * correction;
    velocities(:, 2) = velocities(:, 2) + (1 - eta) * correction;
    tether_state = coa.util.joinState(positions, velocities);
end
