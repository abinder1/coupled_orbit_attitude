% Copyright (c) 2026 Andrew Binder

function rhs = truthDynamicsFunction(config, parameters)
    % TRUTHDYNAMICSFUNCTION Build the ephemeris tether truth RHS (state only).
    %   rhs = coa.sim.internal.truth.truthDynamicsFunction(config, parameters)
    % rhs(time, state) returns the 18x1 rate of the 18x1 pulsating state.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
    end
    rhs = @(time, state) ...
        coa.sim.internal.truth.truthDerivative(time, state, config, parameters);
end
