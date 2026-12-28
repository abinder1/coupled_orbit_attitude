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
    % Pick the rate once: an integration calls it hundreds of times.
    [rate, inputs] = coa.compiled.pick("truthRate", {parameters});
    rhs = @(time, state) rate(time, state, tether, inputs{1});
end
