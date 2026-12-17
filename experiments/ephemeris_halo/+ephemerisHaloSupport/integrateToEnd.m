% Copyright (c) 2026 Andrew Binder

function solution = integrateToEnd(rhs, time_span, state, ode_options)
    % INTEGRATETOEND Integrate with ode113, erroring if it stops early.
    %   solution = ephemerisHaloSupport.integrateToEnd(rhs, time_span, state,
    %   ode_options) integrates rhs(time, state) with ode113 from time_span(1)
    %   to time_span(2) and returns the solution struct, for deval. Errors
    %   with ephemerisHaloSupport:integrateToEnd:IncompletePropagation if the
    %   integration stops before time_span(2).
    solution = ode113(rhs, time_span, state, ode_options);
    if solution.x(end) ~= time_span(end)
        error('ephemerisHaloSupport:integrateToEnd:IncompletePropagation', ...
              'Propagation stopped at t = %.17g before reaching t = %.17g.', ...
              solution.x(end), time_span(end));
    end
end
