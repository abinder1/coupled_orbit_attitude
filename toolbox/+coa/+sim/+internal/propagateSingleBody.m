% Copyright (c) 2026 Andrew Binder

function state = propagateSingleBody(state_0, time_span, rhs)
    % PROPAGATESINGLEBODY Coast [p; v] between the specified absolute scenario times.
    % time_span may run backward; returns the state at time_span(end).
    solution = ode113(rhs, time_span, state_0, ...
                      odeset('AbsTol', 1e-10, 'RelTol', 1e-10));
    if solution.x(end) ~= time_span(end)
        error('coa:sim:internal:rendezvousState:PayloadIncomplete', ...
              'Payload propagation did not reach the requested time.');
    end
    state = solution.y(:, end);
end
