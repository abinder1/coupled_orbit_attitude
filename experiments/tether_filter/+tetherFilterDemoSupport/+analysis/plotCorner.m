% Copyright (c) 2026 Andrew Binder

function plotCorner(monte_carlo, config)
    % PLOTCORNER Corner plot of the 18 state errors at each endpoint.
    import tetherFilterDemoSupport.*
    if PlotOutput.plotMode(config, 'corner') == "off"
        return
    end
    colors = lines(3);
    colors = colors(arrayfun(@bodyOf, 1:18), :);
    for endpoint = monte_carlo.endpoints
        drawCornerPlot(config, 'corner', ...
                       "Error corner plot, " + endpoint.label, ...
                       endpoint.errors, ...
                       endpoint.covariance, ...
                       stateLabels(), colors, ...
                       sprintf('Error corner plot at %s, %d runs', ...
                               endpoint.label, monte_carlo.run_count));
    end
end
