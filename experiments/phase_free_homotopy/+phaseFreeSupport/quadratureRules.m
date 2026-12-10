% Copyright (c) 2026 Andrew Binder

function [gauss_nodes, gauss_weights, lobatto_nodes] = ...
        quadratureRules(gauss_count, degree)
    % QUADRATURERULES Gauss-Legendre quadrature and Lobatto (LGL) phase nodes.
    %   [gauss_nodes, gauss_weights, lobatto_nodes] =
    %   phaseFreeSupport.quadratureRules(gauss_count, degree) returns the
    %   gauss_count-point Gauss-Legendre rule on [-1, 1] (column nodes and
    %   weights, Golub-Welsch) and the degree + 1 Legendre-Gauss-Lobatto
    %   nodes: the endpoints and the roots of P_degree'.
    %   Supports eq:pfe-variables
    %   (docs/derivations/phase_free_homotopy_euclidean.tex).
    arguments
        gauss_count (1, 1) double {mustBeInteger, mustBePositive}
        degree (1, 1) double {mustBeInteger, mustBePositive}
    end

    if gauss_count == 1
        gauss_nodes = 0;
        gauss_weights = 2;
    else
        k = 1:gauss_count - 1;
        off = k ./ sqrt(4 * k.^2 - 1);
        [vectors, values] = eig(diag(off, 1) + diag(off, -1));
        [gauss_nodes, order] = sort(diag(values));
        gauss_weights = 2 * vectors(1, order)'.^2;
    end

    % Roots of P_q' are the Gauss-Jacobi(1, 1) nodes of order q - 1.
    interior = zeros(0, 1);
    if degree > 1
        m = degree - 1;
        k = (1:m - 1)';
        off = sqrt(k .* (k + 2) ./ ((2 * k + 1) .* (2 * k + 3)));
        interior = sort(eig(diag(off, 1) + diag(off, -1)));
    end
    lobatto_nodes = [-1; interior; 1];
end
