% Copyright (c) 2026 Andrew Binder

function acceleration = ephemerisPulsatingAcceleration(time, pulsating, parameters)
    % EPHEMERISPULSATINGACCELERATION Evaluate ephemeris d^2(rho)/dt^2.
    %   a = coa.orbit.ephemerisPulsatingAcceleration(time, pulsating,
    %   parameters) returns the pulsating-frame acceleration of
    %   emframe.dynamics.pulsatingRotating for pulsating = [rho; d(rho)/dt].
    %   time, the state's rates, and parameters use the same physical or
    %   solver-scaled units. Requires the ephem_integrator toolbox on the
    %   MATLAB path.
    %   Implements eq:pf-rotating-ephemeris-acceleration
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        time (1, 1) double {mustBeReal, mustBeFinite}
        pulsating (6, 1) double {mustBeReal, mustBeFinite}
        parameters (1, 1) struct
    end

    derivative = emframe.dynamics.pulsatingRotating(time, pulsating, parameters);
    acceleration = derivative(4:6);
end
