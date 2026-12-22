% Copyright (c) 2026 Andrew Binder

function solution = integrateToEnd(rhs, time_span, state, ode_options)
    % INTEGRATETOEND Integrate with ode113, erroring if it stops early.
    %   solution = coa.util.integrateToEnd(rhs, time_span, state, ode_options)
    %   integrates rhs(time, state) with ode113 from time_span(1) to
    %   time_span(2) (1x2, either direction) from the column state, with
    %   odeset options ode_options, and returns the solution struct, for
    %   deval. Errors with coa:util:integrateToEnd:IncompletePropagation if
    %   the integration stops before time_span(2), as ode113 does at a
    %   singularity or a terminal event.
    arguments
        rhs (1, 1) function_handle
        time_span (1, 2) double {mustBeReal, mustBeFinite}
        state (:, 1) double
        ode_options (1, 1) struct
    end

    solution = ode113(rhs, time_span, state, ode_options);
    if solution.x(end) ~= time_span(end)
        error('coa:util:integrateToEnd:IncompletePropagation', ...
              'Propagation stopped at t = %.17g before reaching t = %.17g.', ...
              solution.x(end), time_span(end));
    end
end
