% Copyright (c) 2026 Andrew Binder

function state = rendezvousState(tether_state, duration, ...
                                 tether_rhs, payload_rhs)
    % RENDEZVOUSSTATE Use absolute solver times for both legs of rendezvous.
    import coa.sim.*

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

    [final_positions, final_velocities] = coa.util.splitState(final_tether_state);
    catch_state = [final_positions(:, 2); final_velocities(:, 2)];
    payload_state = coa.sim.internal.propagateSingleBody(catch_state, [duration, 0], ...
                                                         payload_rhs);

    % Append the payload as body 3.
    state = coa.util.joinState([positions, payload_state(1:3)], ...
                               [velocities, payload_state(4:6)]);
end
