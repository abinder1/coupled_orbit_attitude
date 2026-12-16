% Copyright (c) 2026 Andrew Binder

function solution = propagateFilter(rhs, time_span, state, options)
    % PROPAGATEFILTER Reject a solver that stops before its requested measurement time.
    % Returns the ode113 solution of rhs over time_span from state.
    solution = ode113(rhs, time_span, state, options);
    if solution.x(end) ~= time_span(end)
        error('coa:sim:internal:propagateFilter:IncompletePropagation', ...
              'Filter propagation did not reach the requested time.');
    end
end
