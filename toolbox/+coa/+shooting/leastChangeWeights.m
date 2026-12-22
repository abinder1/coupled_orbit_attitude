% Copyright (c) 2026 Andrew Binder

function weights = leastChangeWeights(count)
    % LEASTCHANGEWEIGHTS Diagonal weights of the least-change cost.
    %   weights = coa.shooting.leastChangeWeights(count) returns the sparse
    %   diagonal weight matrix W of eq:hh-cost for a reference of count
    %   patches, ordered as coa.shooting.packVariables orders the shooting
    %   variables: 1 on each of the 6 * count state components, 0 on the
    %   count - 1 durations (free to stretch) and 1e-3 on the count - 1 free
    %   epochs. Implements the weights of eq:hh-cost
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        count (1, 1) double {mustBeInteger, mustBeGreaterThan(count, 1)}
    end

    % w_tau of eq:hh-cost: an epoch shift costs a thousandth as much as a
    % state change of the same size.
    epoch_weight = 1e-3;

    layout = coa.shooting.internal.variableLayout(count);
    diagonal = zeros(layout.variable_count, 1);
    diagonal(layout.states) = 1;
    diagonal(layout.epochs(2:end)) = epoch_weight;
    weights = spdiags(diagonal, 0, layout.variable_count, layout.variable_count);
end
