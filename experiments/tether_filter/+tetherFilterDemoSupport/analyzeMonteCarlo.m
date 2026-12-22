% Copyright (c) 2026 Andrew Binder

function analyzeMonteCarlo(monte_carlo, config, options)
    % ANALYZEMONTECARLO Run every Monte Carlo report and plot, in order.
    %   tetherFilterDemoSupport.analyzeMonteCarlo(monte_carlo, config, options)
    % To add an analysis, write a function in +plots or +reports taking
    % (monte_carlo, config, options) -- a report, a plot, or both -- and call it here.
    % plotMeasurementHistory says how it normalizes innovations and residuals.
    import tetherFilterDemoSupport.*
    import tetherFilterDemoSupport.plots.*
    import tetherFilterDemoSupport.reports.*
    reportAnees(monte_carlo, options);
    plotAnees(monte_carlo, options);
    plotCorner(monte_carlo, options);
    plotMeasurementHistory(monte_carlo, config, options, 'innovation', ...
                           'innovation_covariance', "Pre-fit innovations");
    plotMeasurementHistory(monte_carlo, config, options, 'residual', ...
                           'residual_covariance', "Post-fit residuals");
    plotRmse(monte_carlo, config, options);
    reportRelativeState(monte_carlo, config);
    plotRelativeCorner(monte_carlo, config, options);
end
