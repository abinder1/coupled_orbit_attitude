% Copyright (c) 2026 Andrew Binder

function rhs = filterRhs(config, parameters)
    % FILTERRHS State and covariance rate of the filter's Earth-Moon model.
    %   rhs = coa.sim.internal.estimate.filterRhs(config, parameters)
    % returns the function rate = rhs(time, packed) that ode113 integrates.
    % packed is [x; P(:)], pulsating, at nondimensional time, and rate its
    % 342x1 rate per solver time. The filter keeps only the Earth's and Moon's
    % point-mass gravity, exact in the ephemeris Earth-Moon frame; truth adds
    % the other attractors.
    %
    % rhs gives what coa.filter.stateCovarianceRhs gives with
    % coa.orbit.pulsatingEarthMoon as accel_fn, but costs less per call: the
    % settings are read and checked here, once, and the frame terms are formed
    % once per call for all three bodies. The tether reference is checked over
    % [0, config.duration]. A packed that is not finite is an error.
    %   Implements eq:pf-covariance-propagation (docs/derivations/pulsating_filter.tex).
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
    end

    model = coa.sim.internal.estimate.filterModel(config, parameters);
    rhs = @(time, packed) packedRate(time, packed, model);
end

function rate = packedRate(time, packed, model)
    % PACKEDRATE The full rate from the half that the filter integrates.
    half = coa.sim.internal.estimate.packHalf(packed);
    half_rate = coa.sim.internal.estimate.filterRate(time, half, model);
    [state_rate, covariance_rate] = coa.sim.internal.estimate.unpackHalf(half_rate);
    rate = coa.filter.packStateCovariance(state_rate, covariance_rate);
end
