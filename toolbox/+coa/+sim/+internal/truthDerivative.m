% Copyright (c) 2026 Andrew Binder

function derivative = truthDerivative(time, state, config, ephemeris)
    % TRUTHDERIVATIVE Ephemeris tether truth derivative in pulsating coordinates.
    import coa.sim.internal.frameScales
    frame = frameScales(time, ephemeris);
    reference = coa.sim.internal.tetherReference(time, config);
    free = @(t, x) coa.orbit.ephemerisPulsatingAcceleration(t, x, ephemeris);
    propagate = @coa.tether.threeBodyRhs;
    derivative = propagate(time, state, config.mass_2_fraction, frame, ...
                           reference, free);
end
