% Copyright (c) 2026 Andrew Binder

function plotCorner(monte_carlo, options)
    % PLOTCORNER Corner plot of the 18 state errors at each endpoint.
    %   tetherFilterSupport.plots.plotCorner(monte_carlo, options)
    % Off by default: 18 x 18 cells are slow to draw. Cells are colored by
    % body.
    if string(options.plot_modes.corner) == "off"
        return
    end

    % Each body's position and velocity rows share its color.
    body_colors = coa.figures.palette().series;
    colors = zeros(18, 3);
    for body = 1:3
        colors(coa.util.bodyRows(body), :) = repmat(body_colors(body, :), 6, 1);
    end

    for endpoint = monte_carlo.endpoints
        drawCornerPlot(options, 'corner', endpoint.errors, ...
                       endpoint.covariance, ...
                       "name", "Error corner plot, " + endpoint.label, ...
                       "labels", stateLabels(), "colors", colors, ...
                       "title_text", ...
                       sprintf('Error corner plot at %s, %d runs', ...
                               endpoint.label, monte_carlo.run_count));
    end
end

function labels = stateLabels()
    % STATELABELS Short labels p<body><axis> and v<body><axis> in state-vector order.
    axes_names = ["x", "y", "z"];
    labels = strings(1, 18);
    for body = 1:3
        labels(coa.util.positionRows(body)) = "p" + body + axes_names;
        labels(coa.util.velocityRows(body)) = "v" + body + axes_names;
    end
end
