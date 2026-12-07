% Copyright (c) 2026 Andrew Binder

function solution = propagateTruth(initial_state, duration, rhs)
    % PROPAGATETRUTH Propagate through the entire requested scenario window.
    solution = ode113(rhs, [0, duration], initial_state, ...
                      odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
    if solution.x(end) ~= duration
        error('coa:sim:internal:propagateTruth:IncompleteTruthPropagation', ...
              'Truth propagation did not reach the scenario end time.');
    end
end
