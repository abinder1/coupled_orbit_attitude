% Copyright (c) 2026 Andrew Binder

function state = rendezvousState(tether_state, duration, ...
                                 tether_rhs, payload_rhs)
    % RENDEZVOUSSTATE Initial state with a payload that meets the catch at duration.
    %   state = coa.sim.internal.truth.rendezvousState(tether_state, duration, ...
    %       tether_rhs, payload_rhs)
    % tether_state is the 12x1 pulsating [p1; p2; v1; v2] at time 0 and
    % duration the nondimensional end time.
    % Propagates the tether forward to duration, then propagates the catch
    % mechanism's final state backward to time 0 as a free body, both legs in
    % absolute solver times, both at the truth tolerances
    % (coa.sim.internal.truth.odeOptions). That gives a payload initial state
    % that meets body 2 at duration to within that integration error, not
    % exactly.
    % Returns the 18x1 pulsating state with the payload as body 3.
    arguments
        tether_state (12, 1) double
        duration (1, 1) double
        tether_rhs (1, 1) function_handle
        payload_rhs (1, 1) function_handle
    end

    % Body 3 is a placeholder here; it does not affect the tether dynamics.
    % Body 2 doubles as a placeholder payload until the rendezvous time.
    placeholder_state = coa.sim.internal.initial.parkPayload(tether_state);
    tether_solution = coa.sim.internal.truth.propagateTruth(placeholder_state, ...
                                                            duration, tether_rhs);
    final_tether_state = tether_solution.y(:, end);

    % Backward leg: from the catch state at duration to time 0.
    [final_positions, final_velocities] = coa.util.splitState(final_tether_state);
    catch_state = [final_positions(:, 2); final_velocities(:, 2)];
    payload_state = coa.sim.internal.truth.propagateSingleBody(catch_state, ...
                                                               [duration, 0], ...
                                                               payload_rhs);

    % Append the payload as body 3.
    [positions, velocities] = coa.util.splitState(tether_state);
    state = coa.util.joinState([positions, payload_state(1:3)], ...
                               [velocities, payload_state(4:6)]);
end
