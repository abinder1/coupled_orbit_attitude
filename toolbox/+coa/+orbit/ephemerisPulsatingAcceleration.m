% Copyright (c) 2026 Andrew Binder

function acceleration = ephemerisPulsatingAcceleration(time, pulsating, parameters)
    % EPHEMERISPULSATINGACCELERATION Evaluate ephemeris d^2(rho)/dt^2.
    %   a = coa.orbit.ephemerisPulsatingAcceleration(time, pulsating,
    %   parameters) returns the pulsating-frame acceleration of
    %   emframe.pulsatingRotatingDerivative for pulsating = [rho; d(rho)/dt].
    %   time, the state's rates, and parameters use the same physical or
    %   solver-scaled units. Requires the ephem_integrator toolbox on the
    %   MATLAB path (docs/guides/pulsating_filter_math.md, section 4.1).
    arguments
        time (1, 1) double {mustBeReal, mustBeFinite}
        pulsating (6, 1) double {mustBeReal, mustBeFinite}
        parameters (1, 1) struct
    end

    derivative = emframe.pulsatingRotatingDerivative(time, pulsating, parameters);
    acceleration = derivative(4:6);
end
