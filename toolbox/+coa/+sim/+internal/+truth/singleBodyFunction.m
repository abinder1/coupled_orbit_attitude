% Copyright (c) 2026 Andrew Binder

function rhs = singleBodyFunction(parameters)
    % SINGLEBODYFUNCTION Free-body RHS for the payload's backward rendezvous leg.
    arguments
        parameters (1, 1) struct
    end
    rhs = @(time, state) ...
        coa.sim.internal.truth.singleBodyDerivative(time, state, parameters);
end
