% Copyright (c) 2026 Andrew Binder

function rhs = truthDynamicsFunction(config)
    % TRUTHDYNAMICSFUNCTION Build the ephemeris tether truth RHS (state only).
    validateConfig(config);
    rhs = @(time, state) truthDerivative(time, state, config);
end
