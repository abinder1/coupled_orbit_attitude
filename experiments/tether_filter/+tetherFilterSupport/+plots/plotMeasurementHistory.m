% Copyright (c) 2026 Andrew Binder

function plotMeasurementHistory(monte_carlo, config, options, value_field, ...
                                covariance_field, ...
                                title_text)
    % PLOTMEASUREMENTHISTORY Plot normalized per-update measurement values.
    %   tetherFilterSupport.plots.plotMeasurementHistory(monte_carlo, ...
    %       config, options, value_field, covariance_field, title_text)
    % One tile per active sensor group. Values are normalized by their
    % predicted sigma, sqrt(diag(S)) for pre-fit innovations and
    % sqrt(diag(R - H P+ H')) for post-fit residuals, so every group shares
    % the same axis and the +/-3 bounds mean the same thing everywhere; where
    % a post-fit sigma falls below options.residual_sigma_floor of the sensor
    % sigma, that floor replaces it and the title counts it. Gray
    % dots are all Monte Carlo runs (reused from the consistency check);
    % colored lines are the single reference filter run.
    % The plot key is the plural of value_field ('innovations' or 'residuals').
    import tetherFilterSupport.plots.*
    key = plural(value_field);
    if string(options.plot_modes.(key)) == "off"
        return
    end

    updates = monte_carlo.reference_updates;
    sigma = sqrt(max(cell2mat(arrayfun(@(u) diag(u.(covariance_field)), ...
                                       updates', 'UniformOutput', false)), 0));
    % Post-fit variances R - H P+ H' can vanish (or round negative) for
    % near-exact measurements; floor sigma at a fraction of the sensor sigma so
    % the normalized values stay finite. Innovations are never affected, since
    % S >= R.
    % The noise sigma is the row norm of the Cholesky factor of R.
    noise_sigma = sqrt(cell2mat(arrayfun(@(u) sum(u.noise_chol.^2, 2), ...
                                         updates', 'UniformOutput', false)));
    sigma_floor = options.residual_sigma_floor * noise_sigma;
    floored = sigma < sigma_floor;
    sigma = max(sigma, sigma_floor);

    % The Monte Carlo runs are normalized by the reference run's sigmas.
    reference = cell2mat(arrayfun(@(u) u.(value_field), updates', ...
                                  'UniformOutput', false)) ./ sigma;
    samples = monte_carlo.(plural(value_field));
    time = monte_carlo.time_minutes;
    groups = coa.meas.groups(config.measurement_sensors);

    % One tile per sensor group, two columns.
    fig = coa.figures.create(options.plot_modes.(key), 'Name', title_text, ...
                             'Color', 'w', 'Position', [60, 60, 1100, 800]);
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
        title(ax, sprintf('%s (%d rows)', groups(g).label, numel(rows)), ...
              'FontSize', 9);
        ylim(ax, [-5, 5]);
    end

    xlabel(layout, 'Time [min]');
    ylabel(layout, 'Value / predicted \sigma');
    title(layout, layoutTitle(title_text, monte_carlo.run_count, floored, options));
    finishFigure(fig, options, key);
end

function text = layoutTitle(title_text, run_count, floored, options)
    % LAYOUTTITLE The figure's title, by line.
    %   A floored sigma is not the predicted one, so a second line counts the
    %   true entries of floored [row, update], if any.
    text = string(sprintf(['%s: reference run (colored, one per row) over %d ' ...
                           'Monte Carlo runs (gray); dashed: \\pm3\\sigma'], ...
                          title_text, run_count));
    if any(floored, 'all')
        text(2) = sprintf(['Predicted \\sigma raised to %g of the sensor \\sigma ' ...
                           'for %d of %d row-and-update pairs'], ...
                          options.residual_sigma_floor, nnz(floored), numel(floored));
    end
end

function name = plural(field)
    % Name of the Monte Carlo array holding a per-update field.
    name = [field, 's'];
end
