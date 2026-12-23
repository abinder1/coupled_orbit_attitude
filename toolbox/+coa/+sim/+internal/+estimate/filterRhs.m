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

    % Reading process_noise or the tether's settings derives them again each
    % time. The reference length is linear, so its ends bound it.
    process_noise = config.process_noise;
    coa.validate.mustBeNoisePsds(process_noise);
    tether_reference = @coa.sim.internal.initial.tetherReference;
    start = tether_reference(0, config);
    coa.validate.mustBeRadialReference(start);
    coa.validate.mustBeRadialReference(tether_reference(config.duration, config));
    eta = config.mass_2_fraction;

    rhs = @(time, packed) packedRate(time, packed, eta, start, process_noise, ...
                                     parameters);
end

function rate = packedRate(time, packed, eta, start, process_noise, parameters)
    % PACKEDRATE Rate of [x; P(:)] from checked settings.
    %   start is the tether reference at time 0; the rest is as in filterRhs.

    % ode113 accepts a NaN without a warning and would return it as a result.
    if ~all(isfinite(packed))
        error('coa:sim:internal:filterRhs:NonFinite', ...
              'The filter''s state or covariance is not finite at t = %.17g.', time);
    end
    [state, covariance] = coa.filter.unpackStateCovariance(packed);
    frame = coa.frame.scales(time, parameters);
    reference = coa.tether.linearReference(time, start.length, start.rate, ...
                                           start.stiffness, start.damping);

    % Each body's Earth-Moon acceleration, from one set of frame terms.
    terms = coa.orbit.internal.earthMoonFrameTerms(frame);
    [positions, velocities] = coa.util.splitState(state);
    bodies = [positions; velocities];
    for body = 3:-1:1
        [free(body).acceleration, free(body).da_dp, free(body).da_dv] = ...
            coa.orbit.internal.earthMoonAcceleration(bodies(:, body), terms);
    end
    [state_rate, jacobian] = ...
        coa.tether.internal.threeBodyRates(state, eta, frame, reference, free);

    % threeBodyRates rejects coincident endpoints, so the direction exists.
    line_of_sight = positions(:, 2) - positions(:, 1);
    noise = coa.filter.internal.noiseCovariance(line_of_sight / norm(line_of_sight), ...
                                                eta, process_noise);
    covariance_rate = coa.filter.internal.covarianceRate(covariance, jacobian, ...
                                                         noise, frame.separation);
    rate = [state_rate; covariance_rate(:)];
end
