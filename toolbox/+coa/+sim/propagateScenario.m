% Copyright (c) 2026 Andrew Binder

function scenario = propagateScenario(initial_state, config)
    % PROPAGATESCENARIO Propagate the nominal truth shared by every trial.
    import coa.sim.*
    rhs = truthDynamicsFunction(config);
    scenario.truth_solution = propagateTruth(initial_state, ...
                                             config.duration, rhs);
end
