% Copyright (c) 2026 Andrew Binder

function state = parkedPayloadState(config, parameters)
    % PARKEDPAYLOADSTATE Initial pulsating truth state with the payload parked.
    %   state = coa.sim.parkedPayloadState(config, parameters) returns the
    %   18x1 pulsating truth state at time 0 of the scenario's tether, with
    %   the payload (body 3) parked on body 2, for runs that propagate only
    %   the tether. parameters is coa.sim.loadEphemeris output.
    %   coa.sim.makeInitialEstimate instead starts the payload where it meets
    %   the catch mechanism at the end of the scenario.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
    end
    import coa.sim.internal.initial.initialTetherState
    import coa.sim.internal.initial.pulsatingTetherState

    rotating = initialTetherState(config, parameters);
    state = coa.sim.internal.initial.parkPayload(pulsatingTetherState(rotating, ...
                                                                      parameters));
end
