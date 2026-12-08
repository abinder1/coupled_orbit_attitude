% Copyright (c) 2026 Andrew Binder

function frame = scales(time, parameters)
    % SCALES Earth-Moon separation, Kepler rate and mass ratio at a time.
    %   frame = coa.frame.scales(time, parameters)
    % parameters is prepared emframe dynamics (coa.sim.loadEphemeris or
    % emframe.prepareScaledDynamics output) and time is in its time unit.
    % frame has fields separation, separation_rate, separation_accel, rate
    % and rate_dot in those units, and mu = GM_Moon / (GM_Earth + GM_Moon).
    %   Implements eq:pf-scaled-frame and eq:pf-kepler-rate
    %   (docs/derivations/pulsating_filter.tex).

    % Columns 1-3 of the Moon query are Earth-relative position, velocity
    % and acceleration.
    relative = parameters.ephemeris.moon(time);
    force = parameters.force;
    total_gm = force.earth_gm + force.moon_gm;
    [length, length_rate, length_accel, rate, rate_dot] = ...
        coa.frame.pulsatingFrameScales(relative(:, 1:3), total_gm);
    frame = struct('separation', length, 'separation_rate', length_rate, ...
                   'separation_accel', length_accel, ...
                   'rate', rate, 'rate_dot', rate_dot, ...
                   'mu', force.moon_gm / total_gm);
end
