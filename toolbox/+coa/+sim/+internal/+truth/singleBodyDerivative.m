% Copyright (c) 2026 Andrew Binder

function derivative = singleBodyDerivative(time, state, parameters)
    % SINGLEBODYDERIVATIVE Free-body ephemeris derivative in pulsating coordinates.
    % state is the 6x1 pulsating [rho; v] at nondimensional time; returns
    % [v; d^2(rho)/dt^2], in nondimensional units per solver time.
    arguments
        time (1, 1) double
        state (6, 1) double
        parameters (1, 1) struct
    end

    acceleration = coa.orbit.ephemerisPulsatingAcceleration(time, state, ...
                                                            parameters);
    derivative = [state(4:6); acceleration];
end
