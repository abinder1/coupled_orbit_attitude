% Copyright (c) 2026 Andrew Binder

function scenario = propagateScenario(initial_state, config, parameters)
    % PROPAGATESCENARIO Propagate the nominal truth shared by every trial.
    %   scenario = coa.sim.propagateScenario(initial_state, config, parameters)
    % initial_state is the 18x1 pulsating truth at time 0 and parameters is
    % coa.sim.loadEphemeris output. scenario.truth_solution is the ode113
    % solution over [0, config.duration], for deval at any scenario time.
    arguments
        initial_state (18, 1) double
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
    end
    import coa.sim.internal.truth.propagateTruth
    import coa.sim.internal.truth.truthDynamicsFunction

    rhs = truthDynamicsFunction(config, parameters);
    scenario.truth_solution = propagateTruth(initial_state, ...
                                             config.duration, rhs);
end
