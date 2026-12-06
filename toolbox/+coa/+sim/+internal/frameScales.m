% Copyright (c) 2026 Andrew Binder

function frame = frameScales(time, parameters)
    % FRAMESCALES Earth-Moon separation and Kepler rate, with derivatives, at a time.
    %   Implements eq:pf-scaled-frame (docs/derivations/pulsating_filter.tex).
    relative = parameters.ephemeris.moon(time);
    force = parameters.force;
    [length, length_rate, length_accel, rate, rate_dot] = ...
        coa.frame.pulsatingFrameScales(relative(:, 1:3), ...
                                       force.earth_gm + force.moon_gm);
    frame = struct('separation', length, 'separation_rate', length_rate, ...
                   'separation_accel', length_accel, ...
                   'rate', rate, 'rate_dot', rate_dot);
end
