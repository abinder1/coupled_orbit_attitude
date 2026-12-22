% Copyright (c) 2026 Andrew Binder

function plotPredictionHistory(history, config, options)
    % PLOTPREDICTIONHISTORY Plot XYZ error magnitudes and componentwise 3-sigma bounds.
    %   tetherFilterSupport.plots.plotPredictionHistory(history, ...
    %       config, options)
    % One figure per body; history is coa.sim.runFilter output, in km and m/s.
    % Its predicted sigmas leave out the tether's curvature term
    % (eq:pf-curvature-split), so after a long coast they are too small.
    import tetherFilterSupport.plots.*
    if string(options.plot_modes.prediction_history) == "off"
        return
    end

    time_minutes = tetherFilterSupport.toMinutes(history.time, config);
    component_colors = coa.figures.palette().series;
    component_names = ["x", "y", "z"];

    for body = 1:3
        % The 9-row position and velocity histories are ordered like the
        % state's position rows, so a body's rows are its position rows.
        body_rows = coa.util.positionRows(body);
        figure_name = options.body_names(body) + " error magnitudes";
        fig = coa.figures.create(options.plot_modes.prediction_history, ...
                                 'Name', figure_name, 'Color', 'w');
        layout = tiledlayout(3, 2, 'TileSpacing', 'compact', ...
                             'Padding', 'compact');

        for component = 1:3
            row = body_rows(component);
            position_axes = nexttile(layout, 2 * component - 1);
            position_error = history.position_error(row, :);
            position_sigma = history.position_sigma(row, :);
            plotErrorMagnitude( ...
                               position_axes, time_minutes, ...
                               position_error, ...
                               position_sigma, config, ...
                               component_colors(component, :));
            title(position_axes, component_names(component) + " position");
            ylabel(position_axes, '|Position error| [km]');

            velocity_axes = nexttile(layout, 2 * component);
            velocity_error = history.velocity_error(row, :);
            velocity_sigma = history.velocity_sigma(row, :);
            plotErrorMagnitude( ...
                               velocity_axes, time_minutes, ...
                               velocity_error, ...
                               velocity_sigma, config, ...
                               component_colors(component, :));
            title(velocity_axes, component_names(component) + " velocity");
            ylabel(velocity_axes, '|Velocity error| [m/s]');
        end

        xlabel(layout, 'Time [min]');
        title(layout, options.body_names(body) + ...
              " component |error| (color) and 3\sigma (shaded)");
        finishFigure(fig, options, 'prediction_history');
    end
end

function plotErrorMagnitude(ax, time, error, sigma, config, color)
    % PLOTERRORMAGNITUDE Draw the magnitude and shade the visible region below 3 sigma.
    hold(ax, 'on');

    bound = 3 * sigma;
    boundary_color = [0.45, 0.45, 0.45];
    plot(ax, time, bound, '-', 'Color', boundary_color, 'LineWidth', 0.5, ...
         'HandleVisibility', 'off');

    update_times = tetherFilterSupport.toMinutes(config.measurement_times, config);
    xline(ax, update_times, ':', 'Color', [0.65, 0.65, 0.65], ...
          'HandleVisibility', 'off');

    plot(ax, time, abs(error), 'Color', color, 'LineWidth', 1.1);
    set(ax, 'YScale', 'log', 'XScale', 'linear');
    limits = ylim(ax);
    % Zero cannot be displayed on a log axis; shade down to its lower limit.
    lower = limits(1);
    shade = fill(ax, [time, fliplr(time)], ...
                 [max(bound, lower), lower * ones(size(time))], ...
                 color, 'FaceAlpha', 0.12, 'EdgeColor', 'none', ...
                 'HandleVisibility', 'off');
    ylim(ax, limits);
    uistack(shade, 'bottom');
    grid(ax, 'on');
end
