% Copyright (c) 2026 Andrew Binder

function derivative = truthDerivative(time, state, config)
    % TRUTHDERIVATIVE Ephemeris tether truth derivative in pulsating coordinates.
    import coa.sim.*
    import coa.sim.internal.*
    parameters = config.ephemeris_parameters;
    frame = frameScales(time, parameters);
    reference = coa.sim.internal.tetherReference(time, config);
    free = @(t, x) coa.orbit.ephemerisPulsatingAcceleration(t, x, parameters);
    propagate = @coa.tether.threeBodyRhs;
    derivative = propagate(time, state, config.mass_2_fraction, frame, ...
                           reference, free);
end
