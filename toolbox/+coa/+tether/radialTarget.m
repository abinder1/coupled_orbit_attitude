% Copyright (c) 2026 Andrew Binder

function [desired_accel, tether_length, tether_rate, pulsating_length, ...
          direction, pulsating_rate] = radialTarget(relative, separation, ...
                                                    separation_rate, ...
                                                    reference_length, ...
                                                    reference_rate, ...
                                                    reference_accel, ...
                                                    stiffness, damping)
    % RADIALTARGET Evaluate the dimensional radial control law.
    %   [desired_accel, tether_length, tether_rate, pulsating_length, ...
    %       direction, pulsating_rate] = coa.tether.radialTarget(relative, ...
    %       separation, separation_rate, reference_length, reference_rate, ...
    %       reference_accel, stiffness, damping)
    % relative is [rho2-rho1; v2-v1], with v = d(rho)/dt. The frame,
    % reference, gains, and outputs use one consistent length/time system,
    % either physical or fixed-scaled. The reference values are instantaneous.
    % pulsating_rate is d(|rho2-rho1|)/dt. desired_accel is the spring-damper
    % target for the dimensional length acceleration; tether_length and
    % tether_rate are the dimensional length separation * |rho2-rho1| and its
    % rate.
    % direction is the unit vector from body 1 to body 2.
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
    % Scalar law inputs; outputs are the target plus the geometry it used.
    %| pragma Justify(metric, "parameters", "scalar radial law");

    d = relative(1:3);
    w = relative(4:6);
    pulsating_length = norm(d);
    if pulsating_length == 0
        error('coa:tether:radialTarget:Coincident', ...
              'Tether endpoints must be distinct.');
    end

    direction = d / pulsating_length;
    pulsating_rate = dot(direction, w);

    % Dimensional length = separation * pulsating length, and its product rule.
    tether_length = separation * pulsating_length;
    tether_rate = separation_rate * pulsating_length + ...
                  separation * pulsating_rate;

    desired_accel = reference_accel - ...
                    stiffness * (tether_length - reference_length) - ...
                    damping * (tether_rate - reference_rate);
end
