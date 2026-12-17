% Copyright (c) 2026 Andrew Binder

function state = propagateSingleBody(state_0, time_span, rhs)
    % PROPAGATESINGLEBODY Coast [p; v] between the specified absolute scenario times.
    % state_0 is the 6x1 [p; v] at time_span(1); time_span is 1x2,
    % nondimensional, and may run backward. Returns the 6x1 state at
    % time_span(end).
    arguments
        state_0 (6, 1) double
        time_span (1, 2) double
        rhs (1, 1) function_handle
    end

    solution = ode113(rhs, time_span, state_0, ...
                      odeset('AbsTol', 1e-10, 'RelTol', 1e-10));
    if solution.x(end) ~= time_span(end)
        error('coa:sim:internal:propagateSingleBody:IncompletePropagation', ...
              'Single-body propagation did not reach the requested time.');
    end
    state = solution.y(:, end);
end
