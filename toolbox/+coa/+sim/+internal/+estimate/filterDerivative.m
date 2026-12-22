% Copyright (c) 2026 Andrew Binder

function derivative = filterDerivative(time, packed, config, parameters, ...
                                       process_noise)
    % FILTERDERIVATIVE CR3BP state and covariance derivative for the filter.
    %   derivative = coa.sim.internal.estimate.filterDerivative(time, packed, ...
    %       config, parameters, process_noise)
    % The filter model replaces the ephemeris with the CR3BP, evaluated in
    % Kepler time from the ephemeris Earth-Moon separation. packed is
    % [x; P(:)], pulsating, at nondimensional time. process_noise holds
    % the PSDs coa.filter.propagate takes, in fixed-scaled solver units.
    % derivative is the 342x1 rate of packed per solver time.
    arguments
        time (1, 1) double
        packed (342, 1) double
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
        process_noise (1, 1) struct
    end

    frame = coa.frame.scales(time, parameters);

    free = @(~, x) coa.orbit.pulsatingCr3bp(x, frame.mu, frame.rate, frame.rate_dot);
    propagate = @coa.filter.propagate;
    derivative = propagate(time, packed, config.mass_2_fraction, frame, ...
                           coa.sim.internal.initial.tetherReference(time, config), ...
                           free, process_noise);
end
