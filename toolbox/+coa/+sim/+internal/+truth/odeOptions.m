% Copyright (c) 2026 Andrew Binder

function options = odeOptions()
    % ODEOPTIONS The truth integration tolerances, shared by every truth leg.
    %   options = coa.sim.internal.truth.odeOptions() returns the odeset
    %   struct that propagateTruth (the 18x1 tether-and-payload truth) and
    %   propagateSingleBody (the payload's backward rendezvous leg) both use,
    %   so the payload meets the catch to the same accuracy the truth has.
    %   The filter's state uses the same two tolerances
    %   (coa.sim.internal.estimate.filterOdeOptions), so the truth adds no
    %   more integration error than the filter it scores. AbsTol 1e-12 is
    %   nondimensional: about 0.4 mm in position at the 384400 km length
    %   scale.
    options = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);
end
