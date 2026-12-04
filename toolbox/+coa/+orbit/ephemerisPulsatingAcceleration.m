% Copyright (c) 2026 Andrew Binder

function acceleration = ephemerisPulsatingAcceleration(time, pulsating, parameters)
    % EPHEMERISPULSATINGACCELERATION Evaluate ephemeris d^2(rho)/d(lambda)^2.
    % pulsating is [rho; d(rho)/d(lambda)]. time, ephemeris derivatives, and
    % force GMs use the same physical or fixed-scaled units as parameters.
    % The Kepler rate defines d(lambda)/d(time); it is not the frame rate.
    % Requires the ephem_integrator toolbox on the MATLAB path.
    arguments
        time (1, 1) double {mustBeReal, mustBeFinite}
        pulsating (6, 1) double {mustBeReal, mustBeFinite}
        parameters (1, 1) struct
    end

    relative = parameters.ephemeris.moon(time);
    force = parameters.force;
    total_gm = force.earthGm + force.moonGm;
    [~, ~, ~, rate, rate_dot] = ...
        coa.frame.pulsatingFrameScales(relative(:, 1:3), total_gm);
    u = pulsating(4:6);
    derivative = emframe.pulsatingRotatingDerivative(time, ...
                                                     [pulsating(1:3); rate * u], ...
                                                     parameters);
    acceleration = (derivative(4:6) - rate_dot * u) / rate^2;
end
