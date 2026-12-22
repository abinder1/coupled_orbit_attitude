% Copyright (c) 2026 Andrew Binder

function tolerance = referenceOdeTolerance()
    % REFERENCEODETOLERANCE ode113 RelTol and AbsTol of the tests' reference arcs.
    %   tolerance = referenceOdeTolerance() returns 1e-13, near the floor of
    %   double precision, so a reference propagation adds as little error as
    %   ode113 allows to the checks that compare against it, and finite
    %   differences of it carry little noise.
    tolerance = 1e-13;
end
