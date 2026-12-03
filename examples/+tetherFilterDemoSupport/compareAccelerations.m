% Copyright (c) 2026 Andrew Binder

function comparison = compareAccelerations(config, time, truth)
    % COMPAREACCELERATIONS Compare free-body models at the supplied truth states.
    % time is nondimensional and truth has one 18-element state per column.
    % CR3BP uses Earth-Moon separation and instantaneous Kepler time scaling.
    % Acceleration arrays are [component, group, sample] in m/s^2.
    validateattributes(time, {'double'}, {'real', 'finite', 'vector', 'nonempty'});
    validateattributes(truth, {'double'}, {'real', 'finite', '2d', 'nrows', 18});
    if size(truth, 2) ~= numel(time)
        error('tetherFilterDemoSupport:compareAccelerations:SampleCount', ...
              'Each sample time must have one truth state.');
    end
    if config.truth_model ~= "ephemeris"
        error('tetherFilterDemoSupport:compareAccelerations:TruthModel', ...
              'The comparison requires ephemeris truth.');
    end

    sample_count = numel(time);
    ephemeris_free = zeros(3, 3, sample_count);
    cr3bp_free = zeros(3, 3, sample_count);
    force = config.ephemeris_parameters.force;
    total_gm = force.earthGm + force.moonGm;
    mu = force.moonGm / total_gm;
    kepler_rate = zeros(1, sample_count);
    to_pulsating = @tetherFilterDemoSupport.rotatingToPulsatingState;
    to_rotating_accel = @tetherFilterDemoSupport.pulsatingToRotatingAcceleration;
    for k = 1:sample_count
        state = truth(:, k);
        relative = config.ephemeris_parameters.ephemeris.moon(time(k));
        [separation, separation_rate, separation_accel, rate, rate_dot] = ...
            tetherFilterDemoSupport.pulsatingFrameScales(relative(:, 1:3), total_gm);
        kepler_rate(k) = rate / config.time_scale;
        for body = 1:3
            rows = 3 * (body - 1) + (1:3);
            body_state = [state(rows); state(rows + 9)];
            derivative = emframe.embRotatingDerivative(time(k), body_state, ...
                                                       config.ephemeris_parameters);
            ephemeris_free(:, body, k) = derivative(4:6);
            pulsating = to_pulsating(body_state, separation, separation_rate, rate);
            pulsating_accel = coa.orbit.cr3bp(pulsating, mu);
            cr3bp_free(:, body, k) = to_rotating_accel(pulsating_accel, pulsating, ...
                                                       separation, separation_rate, ...
                                                       separation_accel, rate, ...
                                                       rate_dot);
        end
    end

    scale = 1000 * config.length_scale / config.time_scale^2;
    eta = config.mass_2_fraction;
    comparison.time_seconds = time(:)' * config.time_scale;
    comparison.truth = truth;
    comparison.mu = mu;
    comparison.kepler_rate = kepler_rate;
    comparison.labels = ["Counterweight (1)", "Catch mechanism (2)", ...
                         "Payload (3)", "Tether center of mass", ...
                         "Body 2 minus body 1"];
    comparison.ephemeris_free = accelerationGroups(ephemeris_free, eta) .* scale;
    comparison.cr3bp_free = accelerationGroups(cr3bp_free, eta) .* scale;
end

function groups = accelerationGroups(acceleration, eta)
    groups = cat(2, acceleration, ...
                 (1 - eta) .* acceleration(:, 1, :) + ...
                 eta .* acceleration(:, 2, :), ...
                 acceleration(:, 2, :) - acceleration(:, 1, :));
end
