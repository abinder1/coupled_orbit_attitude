% Copyright (c) 2026 Andrew Binder

function relative = relativeStateDistribution(endpoint, config)
    % RELATIVESTATEDISTRIBUTION Relative-state errors and covariance.
    %   relative = tetherFilterDemoSupport.relativeStateDistribution(endpoint, ...
    %       config)
    % Errors and covariance of d = [r3 - r2; v3 - v2], expressed in the tether
    % frame of the reference run's estimate at the endpoint, in meters and mm/s.
    % d is linear in the state, so errors and covariance map exactly:
    % e_d = M e, P_d = M P M'. No new samples are needed.
    % relative has fields frame, errors ([runs x 6]), covariance, names and
    % units.

    % Tether frame from the reference estimate of bodies 1 and 2.
    state = endpoint.reference_state;
    position = @coa.util.positionRows;
    velocity = @coa.util.velocityRows;
    frame = coa.tether.alignedAxes(state(position(2)) - state(position(1)), ...
                                   state(velocity(2)) - state(velocity(1)));

    % Selects [r3 - r2; v3 - v2] from the 18-state.
    difference = zeros(6, 18);
    difference(1:3, position(2)) = -eye(3);
    difference(1:3, position(3)) = eye(3);
    difference(4:6, velocity(2)) = -eye(3);
    difference(4:6, velocity(3)) = eye(3);

    % Nondimensional to m and mm/s; a km is 1e6 mm.
    millimeters_per_kilometer = 1e6;
    units = [config.length_scale * coa.util.metersPerKilometer() * ones(3, 1); ...
             config.length_scale / config.time_scale * ...
             millimeters_per_kilometer * ones(3, 1)];
    map = diag(units) * blkdiag(frame, frame) * difference;
    covariance = map * endpoint.covariance * map';

    % errors are rows, so e_d' = e' M'.
    relative.frame = frame;
    relative.errors = endpoint.errors * map';
    relative.covariance = (covariance + covariance') / 2;
    relative.names = ["\Delta r_{e1}", "\Delta r_{e2}", "\Delta r_{e3}", ...
                      "\Delta v_{e1}", "\Delta v_{e2}", "\Delta v_{e3}"];
    relative.units = ["m", "m", "m", "mm/s", "mm/s", "mm/s"];
end
