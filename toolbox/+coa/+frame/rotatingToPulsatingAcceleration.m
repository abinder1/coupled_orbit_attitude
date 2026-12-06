% Copyright (c) 2026 Andrew Binder

function acceleration = rotatingToPulsatingAcceleration(rotating_acceleration, ...
                                                        pulsating, separation, ...
                                                        separation_rate, ...
                                                        separation_accel)
    % ROTATINGTOPULSATINGACCELERATION Convert d^2(r)/dt^2 to d^2(rho)/dt^2.
    %   a = coa.frame.rotatingToPulsatingAcceleration(rotating_acceleration,
    %   pulsating, separation, separation_rate, separation_accel) inverts
    %   coa.frame.pulsatingToRotatingAcceleration, where pulsating is
    %   [rho; v], v = d(rho)/dt, at the same epoch. All rates use one time
    %   unit (docs/guides/pulsating_filter_math.md, section 3).
    arguments
        rotating_acceleration (3, 1) double {mustBeReal, mustBeFinite}
        pulsating (6, 1) double {mustBeReal, mustBeFinite}
        separation (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        separation_rate (1, 1) double {mustBeReal, mustBeFinite}
        separation_accel (1, 1) double {mustBeReal, mustBeFinite}
    end

    rho = pulsating(1:3);
    v = pulsating(4:6);
    transport = separation_accel * rho + 2 * separation_rate * v;
    acceleration = (rotating_acceleration - transport) / separation;
end
