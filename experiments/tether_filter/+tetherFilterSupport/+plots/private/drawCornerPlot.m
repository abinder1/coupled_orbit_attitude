% Copyright (c) 2026 Andrew Binder

function drawCornerPlot(options, key, errors, covariance, appearance)
    % DRAWCORNERPLOT Corner plot of sampled errors against a covariance.
    %   drawCornerPlot(options, key, errors, covariance, "name", name, ...
    %                  "labels", labels, "colors", colors, "title_text", title)
    % plots [runs x n] errors against an n x n covariance, standardized by
    % predicted sigma, so every axis spans the same +/-limit range and cells
    % pack edge to edge with tick labels only on the outer border. The figure
    % is shown or saved according to options.plot_modes.(key).
    %   Diagonal: marginal histogram vs. the predicted N(0,1).
    %   Lower:    samples with the predicted covariance ellipse.
    %   Upper:    sample correlation, with sample minus predicted below it
    %             in parentheses (blue/red = under/over).
    % Name-value arguments (all required): name, labels, colors, title_text.
    arguments
        options (1, 1) struct % plot_modes, corner_ellipse_sigma
        key {mustBeTextScalar} % options.plot_modes field
        errors (:, :) {mustBeNumeric} % [runs x n], state units
        covariance (:, :) {mustBeNumeric} % [n x n], state units squared
        appearance.name {mustBeTextScalar} % figure window name
        appearance.labels {mustBeText} % [lines x n], one column per state
        appearance.colors (:, 3) {mustBeNumeric} % [n x 3] RGB, one per state
        appearance.title_text {mustBeTextScalar} % first sgtitle line
    end
    import tetherFilterSupport.plots.*

    % Standardize by the predicted sigmas.
    sigma = sqrt(diag(covariance));
    z = errors ./ sigma';
    predicted_corr = covariance ./ (sigma * sigma');
    sample_corr = corrcoef(z);
    style = cornerStyle(size(z, 2), size(appearance.labels, 1) > 1, ...
                        options.corner_ellipse_sigma);

    % A square figure at 90% of the smaller screen side.
    screen = get(0, 'ScreenSize');
    side = 0.9 * min(screen(3:4));
    fig = coa.figures.create(options.plot_modes.(key), 'Name', appearance.name, ...
                             'Color', 'w', ...
                             'Position', [screen(1) + 20, screen(2) + 40, side, side]);

    % Cell (i, j): row i from the top, column j from the left.
    for i = 1:style.n
        for j = 1:style.n
            ax = cellAxes(fig, style, i, j);
            if i == j
                drawDiagonalCell(ax, z(:, j), appearance.colors(j, :), style);
            elseif i > j
                pair = [j, i];
                drawLowerCell(ax, z(:, pair), predicted_corr(pair, pair), ...
                              appearance.colors(i, :), style);
            else
                drawUpperCell(ax, sample_corr(i, j), predicted_corr(i, j), style);
            end
            labelBorder(ax, i, j, appearance, style);
        end
    end

    addCorrelationColorbar(fig, style);
    sgtitle(fig, {sprintf('%s, axes in predicted \\sigma', ...
                          appearance.title_text), ...
                  sprintf(['lower: samples with predicted %g\\sigma ' ...
                           'ellipse | diagonal: histogram vs. N(0,1) | ' ...
                           'upper: sample correlation (sample - predicted)'], ...
                          style.ellipse_sigma)}, ...
            'FontSize', 10);
    finishFigure(fig, options, key);
end

function style = cornerStyle(n, two_line_labels, ellipse_sigma)
    % CORNERSTYLE Drawing settings shared by every cell of an n x n corner grid.
    % two_line_labels widens the left and bottom margins for stacked labels;
    % ellipse_sigma is the radius, in predicted sigma, of the lower ellipses.
    style.n = n;
    style.ellipse_sigma = ellipse_sigma;
    style.font_size = max(6, min(10, 60 / n));
    style.marker_size = max(3, min(10, 54 / n));

    % Axes span +/-4 sigma; the colormap runs blue-white-red over
    % +/-corr_limit, and larger mismatches are clipped to the end colors.
    style.limit = 4;
    style.corr_limit = 0.5;
    style.cmap = [linspace(0, 1, 32)', linspace(0, 1, 32)', ones(32, 1); ...
                  ones(32, 1), linspace(1, 0, 32)', linspace(1, 0, 32)'];
    theta = linspace(0, 2 * pi, 100);
    style.unit_circle = [cos(theta); sin(theta)];
    edges = linspace(-style.limit, style.limit, 17);
    style.edges = edges;
    style.grid_points = linspace(-style.limit, style.limit, 200);
    % Patch x-coordinates of every histogram bar at once.
    style.bar_x = [edges(1:end - 1); edges(2:end); ...
                   edges(2:end); edges(1:end - 1)];

    % Figure-fraction margins, with room on the left for two-line labels,
    % and the cell sizes they leave.
    extra = 0.1 * two_line_labels;
    style.margin = struct('left', 0.06 + extra, 'right', 0.10, ...
                          'bottom', 0.06 + 0.5 * extra, 'top', 0.09);
    style.cell_w = (1 - style.margin.left - style.margin.right) / n;
    style.cell_h = (1 - style.margin.bottom - style.margin.top) / n;
end

function ax = cellAxes(fig, style, i, j)
    % CELLAXES Axes for cell (i, j), packed edge to edge at +/-limit.
    % i is the row from the top, j the column from the left.
    position = [style.margin.left + (j - 1) * style.cell_w, ...
                style.margin.bottom + (style.n - i) * style.cell_h, ...
                style.cell_w, style.cell_h];
    limits = [-style.limit, style.limit];
    ax = axes(fig, 'Position', position, 'Box', 'on', ...
              'FontSize', style.font_size, 'TickLength', [0.03, 0.03], ...
              'XLim', limits, 'YLim', limits, ...
              'XTick', [-2, 0, 2], 'YTick', [-2, 0, 2], ...
              'NextPlot', 'add');
end

function drawDiagonalCell(ax, samples, color, style)
    % DRAWDIAGONALCELL Histogram of one standardized error vs. N(0,1).
    % samples is [runs x 1]; color is a 1 x 3 RGB row.
    height = histcounts(samples, style.edges, 'Normalization', 'pdf');
    patch(ax, style.bar_x, [0; 0; 1; 1] * height, color, ...
          'EdgeColor', 'none', 'FaceAlpha', 0.8);
    plot(ax, style.grid_points, ...
         exp(-style.grid_points.^2 / 2) / sqrt(2 * pi), ...
         'k', 'LineWidth', 0.8);
    set(ax, 'YLim', [0, max(0.6, 1.05 * max(height))], 'YTick', []);
end

function drawLowerCell(ax, samples, correlation, color, style)
    % DRAWLOWERCELL Scatter of two standardized errors with the predicted ellipse.
    % samples is [runs x 2] (x then y); correlation is their 2 x 2 predicted
    % correlation; color is a 1 x 3 RGB row.
    scatter(ax, samples(:, 1), samples(:, 2), style.marker_size, color, ...
            'filled', 'MarkerFaceAlpha', 0.5);

    % chol of the 2x2 correlation maps the unit circle to the predicted
    % ellipse_sigma contour.
    ellipse = style.ellipse_sigma * chol(correlation, 'lower') * ...
              style.unit_circle;
    plot(ax, ellipse(1, :), ellipse(2, :), 'k-', 'LineWidth', 0.7);
end

function drawUpperCell(ax, sample, predicted, style)
    % DRAWUPPERCELL Print a correlation and its mismatch, colored by the mismatch.
    % sample and predicted are scalar correlations. The mismatch, sample minus
    % predicted, is in parentheses; its color is clipped at style.corr_limit.
    difference = sample - predicted;
    corr_limit = style.corr_limit;
    level = (min(max(difference, -corr_limit), corr_limit) + corr_limit) / ...
            (2 * corr_limit);
    color_index = 1 + round(level * (size(style.cmap, 1) - 1));
    cell_color = style.cmap(color_index, :);
    set(ax, 'Color', cell_color, 'XTick', [], 'YTick', []);

    % White text on dark cells: below this relative luminance it has more
    % contrast than black (WCAG 2; a power of 2.2 approximates sRGB).
    luminance_limit = 0.179;
    luminance = [0.2126, 0.7152, 0.0722] * (cell_color.^2.2)';
    text_color = repmat(double(luminance < luminance_limit), 1, 3);
    text(ax, 0, 0, {sprintf('%.2f', sample), sprintf('(%+.2f)', difference)}, ...
         'Color', text_color, 'FontSize', style.font_size, ...
         'HorizontalAlignment', 'center');
end

function labelBorder(ax, i, j, appearance, style)
    % LABELBORDER Tick labels and axis labels only on the outer border.
    % i is the row from the top, j the column from the left; appearance
    % holds the per-state labels and colors.
    n = style.n;
    if i < n
        set(ax, 'XTickLabel', []);
    end
    if j > 1 || i == 1
        set(ax, 'YTickLabel', []);
    end
    if i == n
        xlabel(ax, appearance.labels(:, j), ...
               'FontSize', style.font_size + 1, ...
               'Color', appearance.colors(j, :));
    end
    if j == 1
        ylabel(ax, appearance.labels(:, i), ...
               'FontSize', style.font_size + 1, ...
               'Rotation', 0, ...
               'HorizontalAlignment', 'right', ...
               'Color', appearance.colors(i, :));
    end
end

function addCorrelationColorbar(fig, style)
    % ADDCORRELATIONCOLORBAR Colorbar for the upper-triangle colors.
    % A hidden axes carries it, so no visible cell is resized.
    colormap(fig, style.cmap);
    colorbar_ax = axes(fig, 'Position', [0, 0, 1e-3, 1e-3], 'Visible', 'off');
    caxis(colorbar_ax, [-style.corr_limit, style.corr_limit]);
    color_bar = colorbar(colorbar_ax, 'Position', ...
                         [1 - style.margin.right + 0.03, ...
                          style.margin.bottom + 0.3, 0.012, 0.3]);
    color_bar.Label.String = 'Sample - predicted correlation (upper triangle)';
    color_bar.FontSize = 7;
end
