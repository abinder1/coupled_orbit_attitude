% Copyright (c) 2026 Andrew Binder

function rhs = singleBodyFunction(config)
    % SINGLEBODYFUNCTION Free-body RHS for the payload's backward rendezvous leg.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
    end
    parameters = config.ephemeris_parameters;
    rhs = @(time, state) ...
        coa.sim.internal.singleBodyDerivative(time, state, parameters);
end
