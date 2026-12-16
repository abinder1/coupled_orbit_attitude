% Copyright (c) 2026 Andrew Binder

function derivative = singleBodyDerivative(time, state, parameters)
    % SINGLEBODYDERIVATIVE Free-body ephemeris derivative in pulsating coordinates.
    % state is [rho; v]; returns [v; d^2(rho)/dt^2].
    acceleration = coa.orbit.ephemerisPulsatingAcceleration(time, state, ...
                                                            parameters);
    derivative = [state(4:6); acceleration];
end
