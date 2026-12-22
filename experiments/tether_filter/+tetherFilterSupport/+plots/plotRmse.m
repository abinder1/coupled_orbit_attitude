% Copyright (c) 2026 Andrew Binder

function plotRmse(monte_carlo, config, options)
    % PLOTRMSE Plot the Monte Carlo RMSE against the filter's predicted sigma.
    %   tetherFilterSupport.plots.plotRmse(monte_carlo, config, options)
    % Dimensional RMSE over the runs and predicted sigma at each update.
    % Columns are bodies; rows are position (km) and velocity (m/s) axes.
    % RMSE above the predicted sigma means overconfident.
    import tetherFilterSupport.plots.*
    if string(options.plot_modes.rmse) == "off"
        return
    end

    % RMSE over runs and the reference run's predicted sigma, [update, state].
    % reshape, not squeeze, which would turn a single update's row into a column.
    rmse = reshape(sqrt(mean(monte_carlo.errors.^2, 1)), [], coa.util.stateLength());
    sigma = sqrt(max(reshape(diagBlocks(monte_carlo.covariances), ...
                             coa.util.stateLength(), []), 0))';
    position_scale = config.length_scale;                      % km
    velocity_scale = config.length_scale / config.time_scale * ...
                     coa.util.metersPerKilometer();  % m/s
    scale = [position_scale * ones(1, 9), velocity_scale * ones(1, 9)];
    rmse = rmse .* scale;
    sigma = sigma .* scale;

    % 6 x 3 grid: rows x, y, z position then velocity; columns are bodies.
    time = monte_carlo.time_minutes;
    axis_names = ["x", "y", "z"];
    fig = coa.figures.create(options.plot_modes.rmse, ...
                             'Name', 'RMSE vs predicted sigma', ...
                             'Color', 'w', 'Position', [80, 40, 1000, 900]);
    layout = tiledlayout(6, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for row = 1:6
        for body = 1:3
            is_velocity = row > 3;
            axis_index = row - 3 * is_velocity;
            if is_velocity
                body_rows = coa.util.velocityRows(body);
            else
                body_rows = coa.util.positionRows(body);
            end
            state = body_rows(axis_index);

            ax = nexttile(layout);
            hold(ax, 'on');
            plot(ax, time, sigma(:, state), 'k--', 'LineWidth', 1.1);
            plot(ax, time, rmse(:, state), '-o', 'LineWidth', 1.1, ...
                 'MarkerSize', 3, 'Color', [0, 0.447, 0.741]);
            set(ax, 'FontSize', 7, 'YScale', 'log', 'XScale', 'linear');
            grid(ax, 'on');

            % Label only the outer row and column.
            if body == 1
                prefix = ["p", "v"];
                unit = ["km", "m/s"];
                ylabel(ax, sprintf('%s%s [%s]', prefix(1 + is_velocity), ...
                                   axis_names(axis_index), ...
                                   unit(1 + is_velocity)));
            end
            if row == 1
                title(ax, options.body_names(body), 'FontSize', 9);
            end
            if row < 6
                set(ax, 'XTickLabel', []);
            end
        end
    end

    lg = legend(nexttile(1), {'predicted \sigma', 'RMSE'});
    lg.Layout.Tile = 'east';
    lg.FontSize = 8;
    xlabel(layout, 'Time [min]');
    title(layout, sprintf(['RMSE over %d runs vs. predicted \\sigma ' ...
                           '(RMSE above \\sigma: overconfident)'], ...
                          monte_carlo.run_count));
    finishFigure(fig, options, 'rmse');
end

function d = diagBlocks(covariances)
    % Diagonals of every 18x18 page, returned as [18, 1, pages].
    pages = size(covariances, 3);
    d = zeros(18, 1, pages);
    for k = 1:pages
        d(:, 1, k) = diag(covariances(:, :, k));
    end
end
