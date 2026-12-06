% Copyright (c) 2026 Andrew Binder

function derivative = filterDerivative(time, packed, config, process_noise)
    % FILTERDERIVATIVE CR3BP state and covariance derivative for the filter.
    import coa.sim.*
    parameters = config.ephemeris_parameters;
    frame = frameScales(time, parameters);
    force = parameters.force;
    mu = force.moonGm / (force.earthGm + force.moonGm);
    free = @(~, x) coa.orbit.cr3bp(x, mu);
    propagate = @coa.filter.pulsatingTetheredThreeBodyEkfPropagation;
    derivative = propagate(time, packed, config.mass_2_fraction, frame, ...
                           tetherReference(time, config), ...
                           free, process_noise);
end
