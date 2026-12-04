% Copyright (c) 2026 Andrew Binder

function acceleration = pulsatingToRotatingAcceleration(pulsating_acceleration, ...
                                                        pulsating, separation, ...
                                                        separation_rate, ...
                                                        separation_accel, ...
                                                        rate, rate_dot)
    % PULSATINGTOROTATINGACCELERATION Convert d^2(rho)/d(lambda)^2 to d^2(r)/dt^2.
    % Frame quantities and returned acceleration use consistent length/time
    % units; pulsating is [rho; d(rho)/d(lambda)] at the same epoch, where
    % d(lambda)/dt = rate.
    arguments
        pulsating_acceleration (3, 1) double {mustBeReal, mustBeFinite}
        pulsating (6, 1) double {mustBeReal, mustBeFinite}
        separation (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        separation_rate (1, 1) double {mustBeReal, mustBeFinite}
        separation_accel (1, 1) double {mustBeReal, mustBeFinite}
        rate (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        rate_dot (1, 1) double {mustBeReal, mustBeFinite}
    end

    rho = pulsating(1:3);
    u = pulsating(4:6);
    acceleration = separation_accel * rho + ...
                   (2 * separation_rate * rate + separation * rate_dot) * u + ...
                   separation * rate^2 * pulsating_acceleration;
end
