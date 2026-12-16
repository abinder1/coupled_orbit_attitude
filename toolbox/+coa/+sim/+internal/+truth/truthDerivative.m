% Copyright (c) 2026 Andrew Binder

function derivative = truthDerivative(time, state, config, ephemeris)
    % TRUTHDERIVATIVE Ephemeris tether truth derivative in pulsating coordinates.
    % Same tether model as the filter, but each body feels the full DE440
    % ephemeris gravity instead of the CR3BP.

    frame = coa.frame.scales(time, ephemeris);
    reference = coa.sim.internal.initial.tetherReference(time, config);
    free = @(t, x) coa.orbit.ephemerisPulsatingAcceleration(t, x, ephemeris);
    propagate = @coa.tether.threeBodyRhs;
    derivative = propagate(time, state, config.mass_2_fraction, frame, ...
                           reference, free);
end
