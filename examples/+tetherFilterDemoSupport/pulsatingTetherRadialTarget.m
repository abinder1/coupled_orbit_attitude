% Copyright (c) 2026 Andrew Binder

function [desired_accel, length, length_rate, pulsating_length, direction, ...
          pulsating_rate] = pulsatingTetherRadialTarget(relative, separation, ...
                                                        separation_rate, rate, ...
                                                        reference_length, ...
                                                        reference_rate, ...
                                                        reference_accel, ...
                                                        stiffness, damping)
    % PULSATINGTETHERRADIALTARGET Evaluate the dimensional radial control law.
    % relative is [rho2-rho1; u2-u1], with u = d(rho)/d(lambda). The frame,
    % reference, gains, and outputs use one consistent length/time system,
    % either physical or fixed-scaled. The reference values are instantaneous.
    arguments
        relative (6, 1) double {mustBeReal, mustBeFinite}
        separation (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        separation_rate (1, 1) double {mustBeReal, mustBeFinite}
        rate (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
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
        error('tetherFilterDemoSupport:pulsatingTetherRadialTarget:Coincident', ...
              'Tether endpoints must be distinct.');
    end
    direction = d / pulsating_length;
    pulsating_rate = dot(direction, w);
    length = separation * pulsating_length;
    length_rate = separation_rate * pulsating_length + ...
                  separation * rate * pulsating_rate;
    desired_accel = reference_accel - stiffness * (length - reference_length) - ...
                    damping * (length_rate - reference_rate);
end
