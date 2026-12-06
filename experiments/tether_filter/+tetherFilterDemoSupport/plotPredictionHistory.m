% Copyright (c) 2026 Andrew Binder

function plotPredictionHistory(history, config, options)
    % PLOTPREDICTIONHISTORY Plot XYZ error magnitudes and componentwise 3-sigma bounds.
    import tetherFilterDemoSupport.*
    if plotMode(options, 'prediction_history') == "off"
        return
    end
    time_minutes = history.time * config.time_scale / 60;
    component_colors = lines(3);
    component_names = ["x", "y", "z"];
    for body = 1:3
        body_rows = 3 * (body - 1) + (1:3);
        figure_name = options.body_names(body) + " error magnitudes";
        fig = newFigure(options, 'prediction_history', 'Name', ...
                        figure_name, 'Color', 'w');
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
