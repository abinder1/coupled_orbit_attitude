% Copyright (c) 2026 Andrew Binder

function state = rendezvousState(tether_state, duration, ...
                                 tether_rhs, payload_rhs)
    % RENDEZVOUSSTATE Use absolute solver times for both legs of rendezvous.
    % Propagates the tether forward to duration, then propagates the catch
    % mechanism's final state backward to time 0 as a free body. That gives
    % a payload initial state that meets body 2 exactly at duration.
    % Returns the 18x1 pulsating state with the payload as body 3.

    % Body 3 is a placeholder here; it does not affect the tether dynamics.
    % Body 2 doubles as a placeholder payload until the rendezvous time.
    [positions, velocities] = coa.util.splitState(tether_state);
    placeholder_state = coa.util.joinState([positions, positions(:, 2)], ...
                                           [velocities, velocities(:, 2)]);
    tether_solution = ode113(tether_rhs, [0, duration], placeholder_state, ...
                             odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
    if tether_solution.x(end) ~= duration
        error('coa:sim:internal:rendezvousState:TetherIncomplete', ...
              'Tether propagation did not reach the rendezvous time.');
    end
    final_tether_state = tether_solution.y(:, end);

    % Backward leg: from the catch state at duration to time 0.
    [final_positions, final_velocities] = coa.util.splitState(final_tether_state);
    catch_state = [final_positions(:, 2); final_velocities(:, 2)];
    payload_state = coa.sim.internal.truth.propagateSingleBody(catch_state, ...
                                                               [duration, 0], ...
                                                               payload_rhs);

    % Append the payload as body 3.
    state = coa.util.joinState([positions, payload_state(1:3)], ...
                               [velocities, payload_state(4:6)]);
end
