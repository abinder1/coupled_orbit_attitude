% Copyright (c) 2026 Andrew Binder

function comparison = compareAccelerations(config, parameters, time, truth)
    % COMPAREACCELERATIONS Compare free-body models at the supplied truth states.
    %   comparison = tetherFilterDemoSupport.compareAccelerations(config, ...
    %       parameters, time, truth)
    % parameters is coa.sim.loadEphemeris output, time is nondimensional and
    % truth has one 18-element state per column.
    % CR3BP uses Earth-Moon separation and instantaneous Kepler time scaling.
    % Acceleration arrays are [component, group, sample] in m/s^2; the groups
    % are bodies 1-3, the tether center of mass and body 2 minus body 1.
    % comparison also holds time_seconds, truth, mu, kepler_rate (rad/s) and
    % labels.
    validateattributes(time, {'double'}, {'real', 'finite', 'vector', 'nonempty'});
    validateattributes(truth, {'double'}, {'real', 'finite', '2d', 'nrows', 18});
    if size(truth, 2) ~= numel(time)
        error('tetherFilterDemoSupport:compareAccelerations:SampleCount', ...
              'Each sample time must have one truth state.');
    end

    sample_count = numel(time);

    ephemeris_free = zeros(3, 3, sample_count);
    cr3bp_free = zeros(3, 3, sample_count);
    mu = coa.orbit.massRatio(parameters.force);
    kepler_rate = zeros(1, sample_count);
    to_pulsating = @emframe.orbit.rotatingToPulsating;
    to_rotating_accel = @emframe.orbit.pulsatingToRotatingAcceleration;

    for k = 1:sample_count
        state = truth(:, k);
        frame = coa.frame.scales(time(k), parameters);
        kepler_rate(k) = frame.rate / config.time_scale;
        for body = 1:3
            body_state = state(coa.util.bodyRows(body));

            % Ephemeris: the dimensional rotating RHS directly.
            derivative = emframe.dynamics.embRotating(time(k), body_state, ...
                                                      parameters);
            ephemeris_free(:, body, k) = derivative(4:6);

            % CR3BP: convert to pulsating, evaluate, and convert back.
            pulsating = to_pulsating(body_state, frame.separation, ...
                                     frame.separation_rate);
            pulsating_accel = coa.orbit.pulsatingCr3bp(pulsating, mu, frame.rate, ...
                                                       frame.rate_dot);
            cr3bp_free(:, body, k) = to_rotating_accel(pulsating_accel, pulsating, ...
                                                       frame.separation, ...
                                                       frame.separation_rate, ...
                                                       frame.separation_accel);
        end
    end

    % Nondimensional acceleration to m/s^2.
    scale = coa.util.metersPerKilometer() * config.length_scale / config.time_scale^2;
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
    % Append the center of mass, (1 - eta) a1 + eta a2, and a2 - a1 to the
    % three body accelerations along dimension 2.
    groups = cat(2, acceleration, ...
                 (1 - eta) .* acceleration(:, 1, :) + ...
                 eta .* acceleration(:, 2, :), ...
                 acceleration(:, 2, :) - acceleration(:, 1, :));
end
