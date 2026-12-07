% Copyright (c) 2026 Andrew Binder

function scenario = propagateScenario(initial_state, config)
    % PROPAGATESCENARIO Propagate the nominal truth shared by every trial.
    arguments
        initial_state (18, 1) double
        config (1, 1) coa.sim.ScenarioConfig
    end
    import coa.sim.internal.propagateTruth
    import coa.sim.internal.truthDynamicsFunction
    rhs = truthDynamicsFunction(config);
    scenario.truth_solution = propagateTruth(initial_state, ...
                                             config.duration, rhs);
end
