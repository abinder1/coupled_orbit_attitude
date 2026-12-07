% Copyright (c) 2026 Andrew Binder

function state = makeInitialState(config)
    % MAKEINITIALSTATE Initial pulsating truth state of the three bodies.
    % The tether is initialized in rotating coordinates, then converted.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
    end
    import coa.sim.internal.initialTetherState
    import coa.sim.internal.rendezvousState
    import coa.sim.internal.singleBodyFunction
    import coa.sim.internal.truthDynamicsFunction
    rotating = initialTetherState(config);
    parameters = config.ephemeris_parameters;
    tether = coa.sim.internal.pulsatingTetherState(rotating, parameters);
    tether_rhs = truthDynamicsFunction(config);
    payload_rhs = singleBodyFunction(config);
    state = rendezvousState(tether, config.duration, tether_rhs, ...
                            payload_rhs);
end
