% Copyright (c) 2026 Andrew Binder

function jacobian = pulsatingThreeBodyJacobian(separation, separation_rate, rate)
    % PULSATINGTHREEBODYJACOBIAN Map pulsating state to rotating state at fixed time.
    % Both 18-states use positions-then-velocities ordering. Inputs use the
    % rotating state's length and time units.
    arguments
        separation (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        separation_rate (1, 1) double {mustBeReal, mustBeFinite}
        rate (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
    end
    jacobian = [separation * eye(9), zeros(9); ...
                separation_rate * eye(9), separation * rate * eye(9)];
end
