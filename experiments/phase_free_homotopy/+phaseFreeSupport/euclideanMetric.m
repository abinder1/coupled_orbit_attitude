% Copyright (c) 2026 Andrew Binder

function metric_fn = euclideanMetric(weights)
    % EUCLIDEANMETRIC Constant state metric with zero phase derivatives.
    %   metric_fn = phaseFreeSupport.euclideanMetric(weights) returns the
    %   handle [W, W_p, W_pp] = metric_fn(theta) of the contract in
    %   docs/notes/phase_free_prototype.md for the constant symmetric 6-by-6
    %   weights (W = weights, W_p = W_pp = 0), acting on the scaled state
    %   error S of eq:pfe-error. Implements M = diag(m_sigma, W) of eq:pfe-cost
    %   (docs/derivations/phase_free_homotopy_euclidean.tex).
    arguments
        weights (6, 6) double {mustBeReal, mustBeFinite} = eye(6)
    end

    weights = (weights + weights') / 2;
    metric_fn = @(theta) constantMetric(weights);
end

function [weight, weight_p, weight_pp] = constantMetric(weights)
    weight = weights;
    weight_p = zeros(6);
    weight_pp = zeros(6);
end
