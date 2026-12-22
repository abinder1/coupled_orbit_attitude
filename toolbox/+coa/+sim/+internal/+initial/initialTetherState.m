% Copyright (c) 2026 Andrew Binder

function tether_state = initialTetherState(config, parameters)
    % INITIALTETHERSTATE Initialize the tether in fixed-scale rotating coordinates.
    %   tether_state = coa.sim.internal.initial.initialTetherState(config, ...
    %       parameters)
    % tether_state is the 12x1 [p1; p2; v1; v2] at epoch zero, nondimensional,
    % with the velocities corrected from the CR3BP frame rate to the
    % ephemeris frame rate at that epoch.
    %   Implements eq:pf-tether-initial-state (docs/derivations/pulsating_filter.tex).
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
    end

    % Convert km and rad/s to nondimensional units.
    tether_length = config.tether_length_km / config.length_scale;
    spin_rate = config.spin_rate * config.time_scale;
    tether_rate = config.tether_length_rate;
    tether_state = coa.tether.initialState(config.halo_state, ...
                                           tether_length, ...
                                           config.mass_2_fraction, ...
                                           spin_rate, ...
                                           tether_rate, ...
                                           config.tether_direction);

    % coa.tether.initialState assumes the CR3BP frame rate, unit rate about
    % +z. The ephemeris frame turns at frame_rate instead, so add the
    % relative velocity (z_hat - frame_rate) x d, split by mass as in the
    % tether correction so the center of mass is unchanged.
    moon = parameters.ephemeris.moon(0);
    [~, frame_rate] = emframe.orbit.earthMoonFrameKinematics(moon);
    [positions, velocities] = coa.util.splitState(tether_state);
    correction = cross([0; 0; 1] - frame_rate, positions(:, 2) - positions(:, 1));
    eta = config.mass_2_fraction;
    velocities(:, 1) = velocities(:, 1) - eta * correction;
    velocities(:, 2) = velocities(:, 2) + (1 - eta) * correction;
    tether_state = coa.util.joinState(positions, velocities);
end
