% Copyright (c) 2026 Andrew Binder

function plotInnovations(monte_carlo, config, options)
    % PLOTINNOVATIONS Plot pre-fit innovations, normalized by sqrt(diag(S)).
    plotMeasurementHistory(monte_carlo, config, options, 'innovation', ...
                           'innovation_covariance', ...
                           "Pre-fit innovations");
end
