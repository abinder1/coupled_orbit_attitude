% Copyright (c) 2026 Andrew Binder

function solution = propagateTruth(initial_state, duration, rhs)
    % PROPAGATETRUTH Propagate through the entire requested scenario window.
    % Returns the ode113 solution of rhs on [0, duration], for deval.
    % initial_state is the 18x1 state at time 0 and duration the
    % nondimensional end time.
    arguments
        initial_state (18, 1) double
        duration (1, 1) double
        rhs (1, 1) function_handle
    end

    solution = ode113(rhs, [0, duration], initial_state, ...
                      odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
    if solution.x(end) ~= duration
        error('coa:sim:internal:propagateTruth:IncompleteTruthPropagation', ...
              'Truth propagation did not reach the scenario end time.');
    end
end
