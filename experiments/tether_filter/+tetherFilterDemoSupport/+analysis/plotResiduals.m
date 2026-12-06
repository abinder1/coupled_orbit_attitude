% Copyright (c) 2026 Andrew Binder

function plotResiduals(monte_carlo, config, options)
    % PLOTRESIDUALS Plot post-fit residuals, normalized by their predicted sigma.
    % The sigma is sqrt(diag(R - H P+ H')), floored at
    % options.residual_sigma_floor times the sensor sigma.
    plotMeasurementHistory(monte_carlo, config, options, 'residual', ...
                           'residual_covariance', ...
                           "Post-fit residuals");
end
