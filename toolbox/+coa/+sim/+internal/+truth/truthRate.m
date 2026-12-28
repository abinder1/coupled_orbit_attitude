% Copyright (c) 2026 Andrew Binder

function derivative = truthRate(time, state, tether, parameters)
    % TRUTHRATE Ephemeris tether truth rate in pulsating coordinates.
    %   derivative = coa.sim.internal.truth.truthRate(time, state, tether, ...
    %       parameters)
    % Same tether model as the filter, but each body feels the full DE440
    % ephemeris gravity, not only the Earth's and Moon's. state is the 18x1
    % pulsating state [rho1; rho2; rho3; v1; v2; v3] at nondimensional time,
    % tether is coa.sim.internal.truth.tetherModel output and derivative the
    % 18x1 rate per solver time. The three bodies share one ephemeris look-up.
    at_epoch = coa.frame.epochParameters(parameters, time);
    frame = coa.frame.scales(time, at_epoch);
    start = tether.start;
    reference = coa.tether.linearReference(time, start.length, start.rate, ...
                                           start.stiffness, start.damping);
    [positions, velocities] = coa.util.splitState(state);
    bodies = [positions; velocities];
    free = repmat(struct('acceleration', zeros(3, 1)), 1, 3);
    for body = 1:3
        free(body).acceleration = ...
            coa.orbit.ephemerisPulsatingAcceleration(time, bodies(:, body), at_epoch);
    end
    derivative = coa.tether.internal.threeBodyRates(state, tether.eta, frame, ...
                                                    reference, free);
end
