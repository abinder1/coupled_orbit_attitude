% Copyright (c) 2026 Andrew Binder

function rhs = truthDynamicsFunction(config, ephemeris)
    % TRUTHDYNAMICSFUNCTION Build the ephemeris tether truth RHS (state only).
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        ephemeris (1, 1) struct
    end
    rhs = @(time, state) ...
        coa.sim.internal.truth.truthDerivative(time, state, config, ephemeris);
end
