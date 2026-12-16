% Copyright (c) 2026 Andrew Binder

function plotCorner(monte_carlo, options)
    % PLOTCORNER Corner plot of the 18 state errors at each endpoint.
    % Off by default: 18 x 18 cells are slow to draw. Cells are colored by
    % body.
    if string(options.plot_modes.corner) == "off"
        return
    end

    colors = lines(3);
    colors = colors(arrayfun(@bodyOf, 1:18), :);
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
    for index = 1:18
        kind = "p";
        if index > 9
            kind = "v";
        end
        labels(index) = kind + bodyOf(index) + ...
                        axes_names(mod(index - 1, 3) + 1);
    end
end

function body = bodyOf(index)
    % BODYOF Body (1-3) that owns an index of the 18-element state.
    body = mod(floor((index - 1) / 3), 3) + 1;
end
