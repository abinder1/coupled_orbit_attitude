% Copyright (c) 2026 Andrew Binder

function count = continuityRowCount(patches)
    % CONTINUITYROWCOUNT Rows of the continuity constraints for patches.
    %   count = continuityRowCount(patches) returns 7(n - 1) for n patch
    %   nodes (size(patches.states, 2)): a six-row state defect and a
    %   one-row epoch defect for each segment, as eq:hh-constraints in
    %   docs/derivations/ephemeris_halo_homotopy.tex defines them. Tests
    %   size the KKT multipliers with it.
    count = 7 * (size(patches.states, 2) - 1);
end
