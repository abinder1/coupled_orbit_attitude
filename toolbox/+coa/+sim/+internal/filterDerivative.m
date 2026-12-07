% Copyright (c) 2026 Andrew Binder

function derivative = filterDerivative(time, packed, config, process_noise)
    % FILTERDERIVATIVE CR3BP state and covariance derivative for the filter.
    import coa.sim.*
    import coa.sim.internal.*
    parameters = config.ephemeris_parameters;
    frame = frameScales(time, parameters);
    force = parameters.force;
    mu = force.moon_gm / (force.earth_gm + force.moon_gm);
    free = @(~, x) coa.orbit.pulsatingCr3bp(x, mu, frame.rate, frame.rate_dot);
    propagate = @coa.filter.propagate;
    derivative = propagate(time, packed, config.mass_2_fraction, frame, ...
                           coa.sim.internal.tetherReference(time, config), ...
                           free, process_noise);
end
