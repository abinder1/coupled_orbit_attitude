% Copyright (c) 2026 Andrew Binder

function plotResiduals(monte_carlo, config)
    % PLOTRESIDUALS Plot post-fit residuals, normalized by their predicted sigma.
    % The sigma is sqrt(diag(R - H P+ H')), floored at
    % config.residual_sigma_floor times the sensor sigma.
    plotMeasurementHistory(monte_carlo, config, 'residual', ...
                           'residual_covariance', ...
                           "Post-fit residuals");
end
