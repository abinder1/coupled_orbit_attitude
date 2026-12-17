% Copyright (c) 2026 Andrew Binder

function column = epochColumn(count, index)
    % EPOCHCOLUMN Column of a free patch epoch in the packed shooting variables.
    %   column = coa.shooting.internal.epochColumn(count, index) returns where
    %   epoch t_index (index 2..count) of count patches sits in the
    %   coa.shooting.packVariables vector [states(:); durations(:);
    %   epochs(2:end)']: after the 6 * count states and count - 1 durations,
    %   so column = 7 * count + index - 2. The first epoch is fixed and has
    %   no column.
    %   Implements eq:hh-variables (docs/derivations/ephemeris_halo_homotopy.tex).
    column = 7 * count + index - 2;
end
