% Copyright (c) 2026 Andrew Binder

function state = parkPayload(tether_state)
    % PARKPAYLOAD Add a payload parked on body 2 to a tether state.
    %   state = coa.sim.internal.initial.parkPayload(tether_state)
    % tether_state is the 12x1 [p1; p2; v1; v2]; state is the 18x1
    % [p1; p2; p3; v1; v2; v3] with the payload (body 3) at body 2's
    % position and velocity, for runs where only the tether matters.
    arguments
        tether_state (12, 1) double
    end

    [positions, velocities] = coa.util.splitState(tether_state);
    state = coa.util.joinState([positions, positions(:, 2)], ...
                               [velocities, velocities(:, 2)]);
end
