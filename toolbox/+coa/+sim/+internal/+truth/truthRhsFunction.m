% Copyright (c) 2026 Andrew Binder

function rhs = truthRhsFunction(config, parameters)
    % TRUTHRHSFUNCTION Build the ephemeris tether truth RHS (state only).
    %   rhs = coa.sim.internal.truth.truthRhsFunction(config, parameters)
    % rhs(time, state) returns the 18x1 rate of the 18x1 pulsating state.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
    end
    tether = coa.sim.internal.truth.tetherModel(config);
    rhs = @(time, state) ...
        coa.sim.internal.truth.truthRate(time, state, tether, parameters);
end
