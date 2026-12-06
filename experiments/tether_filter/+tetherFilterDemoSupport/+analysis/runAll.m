% Copyright (c) 2026 Andrew Binder

function runAll(monte_carlo, config)
    % RUNALL Run every Monte Carlo report and plot, in order.
    % To add an analysis, write a function in this package taking
    % (monte_carlo, config) -- a report, a plot, or both -- and call it here.
    import tetherFilterDemoSupport.analysis.*
    reportAnees(monte_carlo, config);
    plotAnees(monte_carlo, config);
    plotCorner(monte_carlo, config);
    plotInnovations(monte_carlo, config);
    plotResiduals(monte_carlo, config);
    plotRmse(monte_carlo, config);
    reportRelativeState(monte_carlo, config);
    plotRelativeCorner(monte_carlo, config);
end
