% Copyright (c) 2026 Andrew Binder

function frame = scales(time, parameters)
    % SCALES Earth-Moon separation, Kepler rate and mass ratio at a time.
    %   frame = coa.frame.scales(time, parameters) evaluates the pulsating-frame
    %   scales at a scalar time in the time unit of parameters, the prepared
    %   emframe dynamics (coa.sim.loadEphemeris or emframe.prepareScaledDynamics
    %   output). frame has fields separation, separation_rate and
    %   separation_accel (Earth-Moon distance and its first two derivatives),
    %   rate and rate_dot (the Kepler rate and its derivative), all in the
    %   length and time units of parameters, and mu = GM_Moon / (GM_Earth +
    %   GM_Moon), the instantaneous CR3BP mass ratio.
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
