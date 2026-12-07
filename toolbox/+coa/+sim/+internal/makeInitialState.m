% Copyright (c) 2026 Andrew Binder

function state = makeInitialState(config, ephemeris)
    % MAKEINITIALSTATE Initial pulsating truth state of the three bodies.
    % The tether is initialized in rotating coordinates, then converted.
    % The payload (body 3) starts where it will meet the catch mechanism
    % at the end of the scenario; see coa.sim.internal.rendezvousState.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        ephemeris (1, 1) struct
    end
    import coa.sim.internal.initialTetherState
    import coa.sim.internal.rendezvousState
    import coa.sim.internal.singleBodyFunction
    import coa.sim.internal.truthDynamicsFunction

    rotating = initialTetherState(config, ephemeris);
    tether = coa.sim.internal.pulsatingTetherState(rotating, ephemeris);
    tether_rhs = truthDynamicsFunction(config, ephemeris);
    payload_rhs = singleBodyFunction(ephemeris);
    state = rendezvousState(tether, config.duration, tether_rhs, ...
                            payload_rhs);
end
