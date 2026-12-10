% Copyright (c) 2026 Andrew Binder

function [psi, dpsi] = lagrangeBasis(nodes, xi)
    % LAGRANGEBASIS Lagrange basis polynomials and their derivatives.
    %   [psi, dpsi] = phaseFreeSupport.lagrangeBasis(nodes, xi) evaluates the
    %   basis of the m distinct column nodes at the 1-by-k points xi and
    %   returns m-by-k values and xi-derivatives.
    %   Supports eq:pfe-variables
    %   (docs/derivations/phase_free_homotopy_euclidean.tex).
    arguments
        nodes (:, 1) double {mustBeReal, mustBeFinite}
        xi (1, :) double {mustBeReal, mustBeFinite}
    end

    m = numel(nodes);
    psi = ones(m, numel(xi));
    dpsi = zeros(m, numel(xi));
    for j = 1:m
        others = nodes([1:j - 1, j + 1:m]);
        denominator = prod(nodes(j) - others);
        factors = xi - others;
        psi(j, :) = prod(factors, 1) / denominator;
        total = zeros(1, numel(xi));
        for l = 1:m - 1
            total = total + prod(factors([1:l - 1, l + 1:m - 1], :), 1);
        end
        dpsi(j, :) = total / denominator;
    end
end
