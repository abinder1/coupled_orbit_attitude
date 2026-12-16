% Copyright (c) 2026 Andrew Binder

function rhs = singleBodyFunction(ephemeris)
    % SINGLEBODYFUNCTION Free-body RHS for the payload's backward rendezvous leg.
    arguments
        ephemeris (1, 1) struct
    end
    rhs = @(time, state) ...
        coa.sim.internal.truth.singleBodyDerivative(time, state, ephemeris);
end
