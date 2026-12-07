% Copyright (c) 2026 Andrew Binder

function jacobian = pulsatingThreeBodyJacobian(separation, separation_rate)
    % PULSATINGTHREEBODYJACOBIAN Map pulsating state to rotating state at fixed time.
    %   J = coa.frame.pulsatingThreeBodyJacobian(separation, separation_rate)
    %   returns the 18x18 linear map from [rho1; rho2; rho3; v1; v2; v3],
    %   v = d(rho)/dt, to the rotating state [r1; r2; r3; dr1/dt; dr2/dt;
    %   dr3/dt]. Inputs use the rotating state's length and time units.
    %   Implements eq:pf-three-body-jacobian (docs/derivations/pulsating_filter.tex).
    arguments
        separation (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        separation_rate (1, 1) double {mustBeReal, mustBeFinite}
    end

    % r = l rho and dr/dt = l_dot rho + l v, applied to all three bodies.
    jacobian = [separation * eye(9), zeros(9); ...
                separation_rate * eye(9), separation * eye(9)];
end
