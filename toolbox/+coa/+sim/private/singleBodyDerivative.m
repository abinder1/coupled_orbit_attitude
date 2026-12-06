% Copyright (c) 2026 Andrew Binder

function derivative = singleBodyDerivative(time, state, parameters)
    % SINGLEBODYDERIVATIVE Free-body ephemeris derivative in pulsating coordinates.
    import coa.sim.*
    frame = frameScales(time, parameters);
    acceleration = coa.orbit.ephemerisPulsatingAcceleration(time, state, ...
                                                            parameters);
    derivative = frame.rate * [state(4:6); acceleration];
end
