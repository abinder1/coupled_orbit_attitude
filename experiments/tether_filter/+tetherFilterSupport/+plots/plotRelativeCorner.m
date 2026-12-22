% Copyright (c) 2026 Andrew Binder

function plotRelativeCorner(monte_carlo, config, options)
    % PLOTRELATIVECORNER Corner plot of the tether-frame relative state.
    %   tetherFilterSupport.plots.plotRelativeCorner(monte_carlo, ...
    %       config, options)
    % One 6-D plot per endpoint.
    import tetherFilterSupport.*
    import tetherFilterSupport.plots.*
    if string(options.plot_modes.relative_corner) == "off"
        return
    end

    % Position axes in the palette's blue, velocity axes in its orange.
    series = coa.figures.palette().series;
    colors = [repmat(series(1, :), 3, 1); repmat(series(2, :), 3, 1)];
    for endpoint = monte_carlo.endpoints
        relative = relativeStateDistribution(endpoint, config);

        % Show velocity in m/s rather than mm/s.
        units = diag([1, 1, 1, 1e-3, 1e-3, 1e-3]);
        relative.errors = relative.errors * units;
        relative.covariance = units * relative.covariance * units;
        relative.units(4:6) = "m/s";

        % Two-line labels: the component name, then its predicted sigma.
        sigma = sqrt(diag(relative.covariance));
        labels = strings(2, 6);
        for k = 1:6
            labels(1, k) = relative.names(k);
            labels(2, k) = sprintf('\\sigma=%.2g %s', sigma(k), ...
                                   relative.units(k));
        end

        name = "Relative state corner plot (tether frame), " + endpoint.label;
        plot_title = sprintf(['Error of [r_3-r_2; v_3-v_2] in the ' ...
                              'tether frame at %s, %d runs'], ...
                             endpoint.label, monte_carlo.run_count);
        drawCornerPlot(options, 'relative_corner', relative.errors, ...
                       relative.covariance, "name", name, ...
                       "labels", labels, "colors", colors, ...
                       "title_text", plot_title);
    end
end
