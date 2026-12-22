% Copyright (c) 2026 Andrew Binder

function options = odeOptions()
    % ODEOPTIONS The truth integration tolerances, shared by every truth leg.
    %   options = coa.sim.internal.truth.odeOptions() returns the odeset
    %   struct that propagateTruth (the 18x1 tether-and-payload truth) and
    %   propagateSingleBody (the payload's backward rendezvous leg) both use,
    %   so the payload meets the catch to the same accuracy the truth has.
    %   RelTol 1e-10 is tighter than the filter's own 1e-9
    %   (coa.sim.internal.estimate.filterPass), so the truth adds less
    %   integration error than the filter it scores. AbsTol 1e-12 is
    %   nondimensional: about 0.4 mm in position at the 384400 km length
    %   scale.
    options = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);
end
