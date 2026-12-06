% Copyright (c) 2026 Andrew Binder

function rhs = singleBodyFunction(config)
    % SINGLEBODYFUNCTION Free-body RHS for the payload's backward rendezvous leg.
    validateConfig(config);
    parameters = config.ephemeris_parameters;
    rhs = @(time, state) ...
        singleBodyDerivative(time, state, parameters);
end
