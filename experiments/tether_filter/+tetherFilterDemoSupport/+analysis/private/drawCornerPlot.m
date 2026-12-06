% Copyright (c) 2026 Andrew Binder

function drawCornerPlot(config, key, name, errors, covariance, labels, ...
                        colors, ...
                        title_text)
    % DRAWCORNERPLOT Corner plot of sampled errors against a covariance.
    % Generic corner plot of [runs x n] errors against an n x n covariance,
    % standardized by predicted sigma. Standardizing gives every axis the same
    % +/-limit range, so cells can be packed edge to edge with tick labels only
    % on the outer border. Labels and colors are per state. The figure is shown
    % or saved according to config.plot_modes.(key).
    %   Diagonal: marginal histogram vs. the predicted N(0,1).
    %   Lower:    samples with the predicted covariance ellipse.
    %   Upper:    sample minus predicted correlation (blue/red = under/over).
    import tetherFilterDemoSupport.*
    radius = config.corner_ellipse_sigma;
    sigma = sqrt(diag(covariance));
    z = errors ./ sigma';
    predicted_corr = covariance ./ (sigma * sigma');
    sample_corr = corrcoef(z);
    n = size(z, 2);
    font_size = max(6, min(10, 60 / n));
    marker_size = max(3, min(10, 54 / n));

    limit = 4;
    corr_limit = 0.5;
    cmap = [linspace(0, 1, 32)', linspace(0, 1, 32)', ones(32, 1); ...
            ones(32, 1), linspace(1, 0, 32)', linspace(1, 0, 32)'];
    angle = linspace(0, 2 * pi, 100);
    unit_circle = [cos(angle); sin(angle)];
    edges = linspace(-limit, limit, 17);
    grid_points = linspace(-limit, limit, 200);
    bar_x = [edges(1:end - 1); edges(2:end); edges(2:end); edges(1:end - 1)];

    screen = get(0, 'ScreenSize');
    side = 0.9 * min(screen(3:4));
    fig = PlotOutput.newFigure(config, key, 'Name', name, 'Color', 'w', ...
                               'Position', [screen(1) + 20, ...
                                            screen(2) + 40, side, side]);
    extra = 0.1 * (size(labels, 1) > 1);
    margin = struct('left', 0.06 + extra, 'right', 0.10, ...
                    'bottom', 0.06 + 0.5 * extra, 'top', 0.09);
    cell_w = (1 - margin.left - margin.right) / n;
    cell_h = (1 - margin.bottom - margin.top) / n;

    for i = 1:n
        for j = 1:n
            position = [margin.left + (j - 1) * cell_w, ...
                        margin.bottom + (n - i) * cell_h, cell_w, cell_h];
            ax = axes(fig, 'Position', position, 'Box', 'on', ...
                      'FontSize', font_size, 'TickLength', [0.03, 0.03], ...
                      'XLim', [-limit, limit], 'YLim', [-limit, limit], ...
                      'XTick', [-2, 0, 2], 'YTick', [-2, 0, 2], ...
                      'NextPlot', 'add'); %#ok<LAXES>

            if i == j
                height = histcounts(z(:, j), edges, 'Normalization', 'pdf');
                patch(ax, bar_x, [0; 0; 1; 1] * height, colors(j, :), ...
                      'EdgeColor', 'none', 'FaceAlpha', 0.8);
                plot(ax, grid_points, ...
                     exp(-grid_points.^2 / 2) / sqrt(2 * pi), ...
                     'k', 'LineWidth', 0.8);
                set(ax, 'YLim', [0, max(0.6, 1.05 * max(height))], 'YTick', []);
            elseif i > j
                scatter(ax, z(:, j), z(:, i), marker_size, colors(i, :), ...
                        'filled', 'MarkerFaceAlpha', 0.5);
                pair = [j, i];
                ellipse = radius * chol(predicted_corr(pair, pair), ...
                                        'lower') * ...
                          unit_circle;
                plot(ax, ellipse(1, :), ellipse(2, :), 'k-', 'LineWidth', 0.7);
            else
                difference = sample_corr(i, j) - predicted_corr(i, j);
                level = (min(max(difference, -corr_limit), corr_limit) + ...
                         corr_limit) / (2 * corr_limit);
                color_index = 1 + round(level * (size(cmap, 1) - 1));
                set(ax, 'Color', cmap(color_index, :), ...
                    'XTick', [], 'YTick', []);
                text(ax, 0, 0, sprintf('%+.2f', difference), ...
                     'FontSize', font_size, 'HorizontalAlignment', 'center');
            end

            if i < n
                set(ax, 'XTickLabel', []);
            end
            if j > 1 || i == 1
                set(ax, 'YTickLabel', []);
            end
            if i == n
                xlabel(ax, labels(:, j), 'FontSize', font_size + 1, ...
                       'Color', colors(j, :));
            end
            if j == 1
                ylabel(ax, labels(:, i), 'FontSize', font_size + 1, ...
                       'Rotation', 0, ...
                       'HorizontalAlignment', 'right', 'Color', colors(i, :));
            end
        end
    end

    colormap(fig, cmap);
    colorbar_ax = axes(fig, 'Position', [0, 0, 1e-3, 1e-3], 'Visible', 'off');
    caxis(colorbar_ax, [-corr_limit, corr_limit]);
    bar = colorbar(colorbar_ax, 'Position', ...
                   [1 - margin.right + 0.03, margin.bottom + 0.3, 0.012, 0.3]);
    bar.Label.String = 'Sample - predicted correlation (upper triangle)';
    bar.FontSize = 7;

    sgtitle(fig, {sprintf('%s, axes in predicted \\sigma', title_text), ...
                  sprintf(['lower: samples with predicted %g\\sigma ' ...
                           'ellipse | diagonal: histogram vs. N(0,1) | ' ...
                           'upper: correlation mismatch'], radius)}, ...
            'FontSize', 10);
    PlotOutput.finishFigure(fig, config, key);
end
