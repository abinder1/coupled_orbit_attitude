% Copyright (c) 2026 Andrew Binder

function metric_fn = floquetMetric(basis, weights)
    % FLOQUETMETRIC Mode-weighted Floquet state metric W_F = Z' D Z.
    %   metric_fn = phaseFreeSupport.floquetMetric(basis, weights) returns a
    %   handle [W, W_p, W_pp] = metric_fn(theta) for a scalar unwrapped
    %   Kepler-time phase theta, giving the 6-by-6 metric
    %     W_F(theta) = Z(theta)' D Z(theta),  D = diag(weights),
    %   and its first and second theta-derivatives, from the Fourier fit
    %   basis.zfit of phaseFreeSupport.floquetBasis. weights is the 1-by-6
    %   [d1, d2, dc, dc, du, ds] (nonnegative; the two center weights should
    %   be equal so the cost does not depend on the torus angle).
    %   The handle follows the metric_fn contract of
    %   docs/notes/phase_free_prototype.md and acts on S = L x - h(theta).
    %
    %   Implements eq:pff-metric and eq:pff-metric-derivatives
    %   (docs/derivations/phase_free_homotopy_floquet.tex).
    arguments
        basis (1, 1) struct
        weights (1, 6) double {mustBeReal, mustBeFinite, mustBeNonnegative}
    end
    D = diag(weights);
    zfit = basis.zfit;
    metric_fn = @(theta) evaluate(zfit, D, theta);
end

function [weight, weight_p, weight_pp] = evaluate(zfit, d_matrix, theta)
    if nargout == 1
        Z = reshape(phaseFreeSupport.floquetFourierEval(zfit, theta), 6, 6);
        weight = Z' * d_matrix * Z;
        return
    end
    [z, z_p, z_pp] = phaseFreeSupport.floquetFourierEval(zfit, theta);
    Z = reshape(z, 6, 6);
    Z_p = reshape(z_p, 6, 6);
    Z_pp = reshape(z_pp, 6, 6);
    weight = Z' * d_matrix * Z;
    cross = Z_p' * d_matrix * Z;
    weight_p = cross + cross';
    second = Z_pp' * d_matrix * Z;
    weight_pp = second + second' + 2 * (Z_p' * d_matrix * Z_p);
end
