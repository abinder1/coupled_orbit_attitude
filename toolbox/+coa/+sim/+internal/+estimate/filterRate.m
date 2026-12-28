% Copyright (c) 2026 Andrew Binder

function rate = filterRate(time, half, model)
    % FILTERRATE State and covariance rate of the filter's Earth-Moon model.
    %   rate = coa.sim.internal.estimate.filterRate(time, half, model)
    % half is the 189x1 [x; upper triangle of P] of
    % coa.sim.internal.estimate.packHalf, pulsating, at nondimensional time, and
    % rate its 189x1 rate per solver time. P stays symmetric, so its lower half
    % would only repeat work. model is coa.sim.internal.estimate.filterModel
    % output. The filter keeps only the Earth's and Moon's point-mass gravity,
    % exact in the ephemeris Earth-Moon frame; truth adds the other attractors.
    %
    % rate is what coa.filter.stateCovarianceRhs gives with
    % coa.orbit.pulsatingEarthMoon as accel_fn, but the frame terms are formed
    % once for all three bodies. A half that is not finite is an error.
    %   Implements eq:pf-covariance-propagation (docs/derivations/pulsating_filter.tex).

    % ode113 accepts a NaN without a warning and would return it as a result.
    if ~all(isfinite(half))
        error('coa:sim:internal:filterRate:NonFinite', ...
              'The filter''s state or covariance is not finite at t = %.17g.', time);
    end
    [state, covariance] = coa.sim.internal.estimate.unpackHalf(half);
    at_epoch = coa.frame.epochParameters(model.parameters, time);
    frame = coa.frame.scales(time, at_epoch);
    start = model.tether.start;
    reference = coa.tether.linearReference(time, start.length, start.rate, ...
                                           start.stiffness, start.damping);

    % Each body's Earth-Moon acceleration, from one set of frame terms.
    terms = coa.orbit.internal.earthMoonFrameTerms(frame);
    [positions, velocities] = coa.util.splitState(state);
    bodies = [positions; velocities];
    free = repmat(struct('acceleration', zeros(3, 1), 'da_dp', zeros(3), ...
                         'da_dv', zeros(3)), 1, 3);
    for body = 1:3
        [free(body).acceleration, free(body).da_dp, free(body).da_dv] = ...
            coa.orbit.internal.earthMoonAcceleration(bodies(:, body), terms);
    end
    eta = model.tether.eta;
    [state_rate, jacobian] = ...
        coa.tether.internal.threeBodyRates(state, eta, frame, reference, free);

    % threeBodyRates rejects coincident endpoints, so the direction exists.
    line_of_sight = positions(:, 2) - positions(:, 1);
    noise = coa.filter.internal.noiseCovariance(line_of_sight / norm(line_of_sight), ...
                                                eta, model.process_noise);
    spread = jacobianProduct(jacobian, covariance);

    % P = P', so P F' is the transpose of F P. The noise is defined on the
    % rotating state and drives velocities only, so the squared separation maps
    % it to pulsating coordinates (eq:pf-velocity-noise-transform).
    noise = noise / frame.separation^2;
    rate = zeros(size(half));
    rate(1:18) = state_rate;
    entry = 18;
    for column = 1:18
        for row = 1:column
            entry = entry + 1;
            rate(entry) = spread(row, column) + spread(column, row) + ...
                          noise(row, column);
        end
    end
end

function spread = jacobianProduct(jacobian, covariance)
    % F * P without F's zero blocks: position rates are the velocities, the
    % tethered bodies do not feel body 3, and it does not feel them.
    tethered = [1:6, 10:15];
    payload = [7:9, 16:18];
    spread = zeros(18);
    spread(1:9, :) = covariance(10:18, :);
    for column = 1:18
        for k = 1:numel(tethered)
            factor = covariance(tethered(k), column);
            for row = 10:15
                spread(row, column) = spread(row, column) + ...
                                      jacobian(row, tethered(k)) * factor;
            end
        end
        for k = 1:numel(payload)
            factor = covariance(payload(k), column);
            for row = 16:18
                spread(row, column) = spread(row, column) + ...
                                      jacobian(row, payload(k)) * factor;
            end
        end
    end
end
