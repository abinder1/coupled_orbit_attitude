% Copyright (c) 2026 Andrew Binder

function frame = frameScales(time, parameters)
    % FRAMESCALES Earth-Moon separation and Kepler rate, with derivatives, at a time.
    %   frame = coa.sim.internal.frameScales(time, parameters)
    % parameters is coa.sim.loadEphemeris output and time is nondimensional.
    % frame has fields separation, separation_rate, separation_accel, rate
    % and rate_dot, all nondimensional.
    %   Implements eq:pf-scaled-frame (docs/derivations/pulsating_filter.tex).

    % Columns 1-3 of the Moon query are Earth-relative position, velocity
    % and acceleration.
    relative = parameters.ephemeris.moon(time);
    force = parameters.force;
    [length, length_rate, length_accel, rate, rate_dot] = ...
        coa.frame.pulsatingFrameScales(relative(:, 1:3), ...
                                       force.earth_gm + force.moon_gm);
    frame = struct('separation', length, 'separation_rate', length_rate, ...
                   'separation_accel', length_accel, ...
                   'rate', rate, 'rate_dot', rate_dot);
end
