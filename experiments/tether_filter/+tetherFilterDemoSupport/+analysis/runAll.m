% Copyright (c) 2026 Andrew Binder

function runAll(monte_carlo, config, options)
    % RUNALL Run every Monte Carlo report and plot, in order.
    % To add an analysis, write a function in this package taking
    % (monte_carlo, config, options) -- a report, a plot, or both -- and call it here.
    import tetherFilterDemoSupport.analysis.*
    reportAnees(monte_carlo, options);
    plotAnees(monte_carlo, options);
    plotCorner(monte_carlo, options);
    plotInnovations(monte_carlo, config, options);
    plotResiduals(monte_carlo, config, options);
    plotRmse(monte_carlo, config, options);
    reportRelativeState(monte_carlo, config);
    plotRelativeCorner(monte_carlo, config, options);
end
