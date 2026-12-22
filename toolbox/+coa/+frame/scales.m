% Copyright (c) 2026 Andrew Binder

function frame = scales(time, parameters)
    % SCALES Earth-Moon separation, frame rotation, Kepler rate and mass ratio.
    %   frame = coa.frame.scales(time, parameters) evaluates the pulsating-frame
    %   scales at a scalar time in the time unit of parameters, the prepared
    %   emframe dynamics (coa.sim.loadEphemeris or emframe.prepareScaledDynamics
    %   output). frame has fields separation, separation_rate and
    %   separation_accel (Earth-Moon distance and its first two derivatives),
    %   angular_velocity and angular_accel (3x1, the rotation of the
    %   Earth-Moon axes in those axes and its derivative), rate and rate_dot
    %   (the Kepler rate and its derivative), all in the length and time units
    %   of parameters, and mu = GM_Moon / (GM_Earth + GM_Moon), the
    %   instantaneous CR3BP mass ratio.
    %   Implements eq:pf-scaled-frame, eq:pf-frame-angular-velocity and
    %   eq:pf-kepler-rate (docs/derivations/pulsating_filter.tex).
    arguments
        time (1, 1) double
        parameters (1, 1) struct
    end

    % Columns of the Moon query are Earth-relative position, velocity,
    % acceleration and jerk; only the frame rotation needs the jerk.
    relative = parameters.ephemeris.moon(time);
    [~, angular_velocity, angular_accel] = ...
        emframe.orbit.earthMoonFrameKinematics(relative);

    force = parameters.force;
    total_gm = force.earth_gm + force.moon_gm;
    [separation, separation_rate, separation_accel, rate, rate_dot] = ...
        coa.frame.pulsatingFrameScales(relative(:, 1:3), total_gm);
    frame = struct('separation', separation, 'separation_rate', separation_rate, ...
                   'separation_accel', separation_accel, ...
                   'angular_velocity', angular_velocity, ...
                   'angular_accel', angular_accel, ...
                   'rate', rate, 'rate_dot', rate_dot, ...
                   'mu', coa.orbit.massRatioFromGm(force));
end
