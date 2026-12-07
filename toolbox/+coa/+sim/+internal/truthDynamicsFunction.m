% Copyright (c) 2026 Andrew Binder

function rhs = truthDynamicsFunction(config)
    % TRUTHDYNAMICSFUNCTION Build the ephemeris tether truth RHS (state only).
    arguments
        config (1, 1) coa.sim.ScenarioConfig
    end
    rhs = @(time, state) coa.sim.internal.truthDerivative(time, state, config);
end
