% Copyright (c) 2026 Andrew Binder

function [desired_accel, length, length_rate, pulsating_length, direction, ...
          pulsating_rate] = radialTarget(relative, separation, ...
                                         separation_rate, ...
                                         reference_length, ...
                                         reference_rate, ...
                                         reference_accel, ...
                                         stiffness, damping)
    % RADIALTARGET Evaluate the dimensional radial control law.
    % relative is [rho2-rho1; v2-v1], with v = d(rho)/dt. The frame,
    % reference, gains, and outputs use one consistent length/time system,
    % either physical or fixed-scaled. The reference values are instantaneous.
    % pulsating_rate is d(|rho2-rho1|)/dt.
    %   Implements eq:pf-tether-dimensional-length, eq:pf-spring-damper-target,
    %   eq:pf-scaled-tether (docs/derivations/pulsating_filter.tex).
    arguments
        relative (6, 1) double {mustBeReal, mustBeFinite}
        separation (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        separation_rate (1, 1) double {mustBeReal, mustBeFinite}
        reference_length (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        reference_rate (1, 1) double {mustBeReal, mustBeFinite}
        reference_accel (1, 1) double {mustBeReal, mustBeFinite}
        stiffness (1, 1) double {mustBeReal, mustBeFinite, mustBeNonnegative}
        damping (1, 1) double {mustBeReal, mustBeFinite, mustBeNonnegative}
    end

    d = relative(1:3);
    w = relative(4:6);
    pulsating_length = norm(d);
    if pulsating_length == 0
        error('coa:tether:radialTarget:Coincident', ...
              'Tether endpoints must be distinct.');
    end
    direction = d / pulsating_length;
    pulsating_rate = dot(direction, w);
    length = separation * pulsating_length;
    length_rate = separation_rate * pulsating_length + ...
                  separation * pulsating_rate;
    desired_accel = reference_accel - stiffness * (length - reference_length) - ...
                    damping * (length_rate - reference_rate);
end
