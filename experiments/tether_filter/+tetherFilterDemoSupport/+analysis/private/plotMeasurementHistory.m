% Copyright (c) 2026 Andrew Binder

function plotMeasurementHistory(monte_carlo, config, value_field, ...
                                covariance_field, ...
                                title_text)
    % PLOTMEASUREMENTHISTORY Plot normalized per-update measurement values.
    % One tile per active sensor group. Values are normalized by their predicted
    % sigma, so every group shares the same axis and the +/-3 bounds mean the
    % same thing everywhere. Gray dots are all Monte Carlo runs (reused from
    % the consistency check); colored lines are the single reference filter run.
    % The plot key is the plural of value_field ('innovations' or 'residuals').
    import tetherFilterDemoSupport.*
    key = plural(value_field);
    if PlotOutput.plotMode(config, key) == "off"
        return
    end
    updates = monte_carlo.reference_updates;
    sigma = sqrt(max(cell2mat(arrayfun(@(u) diag(u.(covariance_field)), ...
                                       updates', 'UniformOutput', false)), 0));
    % Post-fit variances R - H P+ H' can vanish (or round negative) for
    % near-exact measurements; floor sigma at a fraction of the sensor sigma so
    % the normalized values stay finite. Innovations are never affected, since
    % S >= R.
    noise_sigma = sqrt(cell2mat(arrayfun(@(u) sum(u.noise_chol.^2, 2), ...
                                         updates', 'UniformOutput', false)));
    sigma = max(sigma, config.residual_sigma_floor * noise_sigma);
    reference = cell2mat(arrayfun(@(u) u.(value_field), updates', ...
                                  'UniformOutput', false)) ./ sigma;
    samples = monte_carlo.(plural(value_field));
    time = monte_carlo.time_minutes;
    groups = coa.meas.measurementGroups(config.measurement_mask);

    fig = PlotOutput.newFigure(config, key, 'Name', title_text, 'Color', ...
                               'w', ...
                               'Position', [60, 60, 1100, 800]);
    layout = tiledlayout(ceil(numel(groups) / 2), 2, ...
                         'TileSpacing', 'compact', 'Padding', 'compact');
    for g = 1:numel(groups)
        ax = nexttile(layout);
        hold(ax, 'on');
        rows = groups(g).rows;
        colors = lines(numel(rows));
        for r = 1:numel(rows)
            normalized = squeeze(samples(:, :, rows(r))) ./ sigma(rows(r), :);
            plot(ax, repmat(time, size(normalized, 1), 1), normalized, '.', ...
                 'Color', [0.7, 0.7, 0.7], 'MarkerSize', 4);
        end
        yline(ax, [-3, 3], 'k--');
        for r = 1:numel(rows)
            plot(ax, time, reference(rows(r), :), 'o', ...
                 'Color', colors(r, :), 'LineWidth', 1, 'MarkerSize', 3);
        end
        grid(ax, 'on');
        title(ax, sprintf('%s (%d rows)', groups(g).name, numel(rows)), ...
              'FontSize', 9);
        ylim(ax, [-5, 5]);
    end
    xlabel(layout, 'Time [min]');
    ylabel(layout, 'Value / predicted \sigma');
    title(layout, ...
          sprintf(['%s: reference run (colored, one per row) over %d ' ...
                   'Monte Carlo runs (gray); dashed: \\pm3\\sigma'], ...
                  title_text, monte_carlo.run_count));
    PlotOutput.finishFigure(fig, config, key);
end

function name = plural(field)
    % Name of the Monte Carlo array holding a per-update field.
    name = [field, 's'];
end
