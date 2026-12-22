% Copyright (c) 2026 Andrew Binder

function state = propagateSingleBody(state_0, time_span, rhs)
    % PROPAGATESINGLEBODY Coast [p; v] between the specified absolute scenario times.
    %   state = coa.sim.internal.truth.propagateSingleBody(state_0, ...
    %       time_span, rhs)
    % state_0 is the 6x1 [p; v] at time_span(1); time_span is 1x2,
    % nondimensional, and may run backward. Returns the 6x1 state at
    % time_span(end), integrated at the truth tolerances
    % (coa.sim.internal.truth.odeOptions). Errors as coa.util.integrateToEnd
    % does if the solver stops early.
    arguments
        state_0 (6, 1) double
        time_span (1, 2) double
        rhs (1, 1) function_handle
    end

    solution = coa.util.integrateToEnd(rhs, time_span, state_0, ...
                                       coa.sim.internal.truth.odeOptions());
    state = solution.y(:, end);
end
