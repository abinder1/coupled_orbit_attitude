% Copyright (c) 2026 Andrew Binder

function plotRelativeCorner(monte_carlo, config, options)
    % PLOTRELATIVECORNER Corner plot of the tether-frame relative state.
    % One 6-D plot per endpoint.
    import tetherFilterDemoSupport.*
    import tetherFilterDemoSupport.analysis.relativeStateDistribution
    if plotMode(options, 'relative_corner') == "off"
        return
    end
    colors = [repmat([0, 0.447, 0.741], 3, 1); ...
              repmat([0.85, 0.325, 0.098], 3, 1)];
    for endpoint = monte_carlo.endpoints
        relative = relativeStateDistribution(endpoint, config);
        units = diag([1, 1, 1, 1e-3, 1e-3, 1e-3]);
        relative.errors = relative.errors * units;
        relative.covariance = units * relative.covariance * units;
        relative.units(4:6) = "m/s";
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
        drawCornerPlot(options, 'relative_corner', name, ...
                       relative.errors, relative.covariance, ...
                       labels, colors, plot_title);
    end
end
