% Copyright (c) 2026 Andrew Binder

function state = makeInitialState(config, parameters)
    % MAKEINITIALSTATE Initial pulsating truth state of the three bodies.
    %   state = coa.sim.internal.initial.makeInitialState(config, parameters)
    % state is the 18x1 pulsating [p1; p2; p3; v1; v2; v3] at epoch zero.
    % The tether is initialized in rotating coordinates, then converted.
    % The payload (body 3) starts where it will meet the catch mechanism
    % at the end of the scenario; see coa.sim.internal.truth.rendezvousState.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
    end
    import coa.sim.internal.initial.initialTetherState
    import coa.sim.internal.truth.rendezvousState

    rotating = initialTetherState(config, parameters);
    tether = coa.sim.internal.initial.pulsatingTetherState(rotating, parameters);
    state = rendezvousState(tether, config.duration, ...
                            coa.sim.internal.truth.tetherModel(config), parameters);
end
