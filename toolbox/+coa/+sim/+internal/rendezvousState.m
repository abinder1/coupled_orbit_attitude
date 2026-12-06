% Copyright (c) 2026 Andrew Binder

function state = rendezvousState(tether_state, duration, ...
                                 tether_rhs, payload_rhs)
    % RENDEZVOUSSTATE Use absolute solver times for both legs of rendezvous.
    import coa.sim.*

    % Body 3 is a placeholder here; it does not affect the tether dynamics.
    placeholder_state = [tether_state(1:6); tether_state(4:6); ...
                         tether_state(7:12); tether_state(10:12)];
    tether_solution = ode113(tether_rhs, [0, duration], placeholder_state, ...
                             odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
    if tether_solution.x(end) ~= duration
        error('coa:sim:internal:rendezvousState:TetherIncomplete', ...
              'Tether propagation did not reach the rendezvous time.');
    end
    final_tether_state = tether_solution.y(:, end);

    catch_state = [final_tether_state(4:6); final_tether_state(13:15)];
    payload_state = propagateSingleBody(catch_state, [duration, 0], ...
                                        payload_rhs);

    % Reorder [p1; p2; v1; v2; p3; v3] as [p1; p2; p3; v1; v2; v3].
    combined_state = [tether_state; payload_state];
    state = [combined_state(1:6); combined_state(13:15); ...
             combined_state(7:12); combined_state(16:18)];
end
