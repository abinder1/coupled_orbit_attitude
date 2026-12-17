% Copyright (c) 2026 Andrew Binder

function rhs = truthDynamicsFunction(config, parameters)
    % TRUTHDYNAMICSFUNCTION Build the ephemeris tether truth RHS (state only).
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
    end
    rhs = @(time, state) ...
        coa.sim.internal.truth.truthDerivative(time, state, config, parameters);
end
