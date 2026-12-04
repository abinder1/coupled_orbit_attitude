% Copyright (c) 2026 Andrew Binder

function acceleration = rotatingToPulsatingAcceleration(rotating_acceleration, ...
                                                        pulsating, separation, ...
                                                        separation_rate, ...
                                                        separation_accel, ...
                                                        rate, rate_dot)
    % ROTATINGTOPULSATINGACCELERATION Convert d^2(r)/dt^2 to d^2(rho)/d(lambda)^2.
    % Frame quantities and rotating acceleration use consistent length/time
    % units; pulsating is [rho; d(rho)/d(lambda)] at the same epoch, where
    % d(lambda)/dt = rate.
    arguments
        rotating_acceleration (3, 1) double {mustBeReal, mustBeFinite}
        pulsating (6, 1) double {mustBeReal, mustBeFinite}
        separation (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        separation_rate (1, 1) double {mustBeReal, mustBeFinite}
        separation_accel (1, 1) double {mustBeReal, mustBeFinite}
        rate (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        rate_dot (1, 1) double {mustBeReal, mustBeFinite}
    end

    rho = pulsating(1:3);
    u = pulsating(4:6);
    transport = separation_accel * rho + ...
                (2 * separation_rate * rate + separation * rate_dot) * u;
    acceleration = (rotating_acceleration - transport) / (separation * rate^2);
end
