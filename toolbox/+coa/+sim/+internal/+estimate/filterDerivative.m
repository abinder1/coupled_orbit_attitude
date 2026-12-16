% Copyright (c) 2026 Andrew Binder

function derivative = filterDerivative(time, packed, config, ephemeris, ...
                                       process_noise)
    % FILTERDERIVATIVE CR3BP state and covariance derivative for the filter.
    % The filter model replaces the ephemeris with the CR3BP, evaluated in
    % Kepler time from the ephemeris Earth-Moon separation. packed is
    % [x; P(:)], pulsating, at nondimensional time.
    frame = coa.frame.scales(time, ephemeris);

    free = @(~, x) coa.orbit.pulsatingCr3bp(x, frame.mu, frame.rate, frame.rate_dot);
    propagate = @coa.filter.propagate;
    derivative = propagate(time, packed, config.mass_2_fraction, frame, ...
                           coa.sim.internal.initial.tetherReference(time, config), ...
                           free, process_noise);
end
