% Copyright (c) 2026 Andrew Binder

function solution = propagateFilter(rhs, time_span, state, options)
    % PROPAGATEFILTER Reject a solver that stops before its requested measurement time.
    % Returns the ode113 solution of rhs over the 1x2 time_span (start and
    % measurement time, nondimensional) from the packed column state, with
    % odeset options.
    arguments
        rhs (1, 1) function_handle
        time_span (1, 2) double
        state (:, 1) double
        options (1, 1) struct
    end

    solution = ode113(rhs, time_span, state, options);
    if solution.x(end) ~= time_span(end)
        error('coa:sim:internal:propagateFilter:IncompletePropagation', ...
              'Filter propagation did not reach the requested time.');
    end
end
