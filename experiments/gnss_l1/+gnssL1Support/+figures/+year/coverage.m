% Copyright (c) 2026 Andrew Binder

function coverage(fit, base_path)
    % COVERAGE How much of the year a constant diagonal R covers.
    %   gnssL1Support.figures.year.coverage(fit, base_path) draws three
    %   panels side by side and saves them:
    %     (a) the coverage ladder: the sigmas of the smallest diagonal R
    %         that covers each share of the fixes, log
    %     (b) each axis sigma of the fixes as a cumulative share, with the
    %         rounded R's sigmas as dashed lines
    %     (c) the share of each month's fixes the fitted and rounded R cover
    %
    %   Args:
    %     fit: struct with
    %       levels           1-by-L shares of fixes on the ladder, (0, 1]
    %       ladder_sigma_m   3-by-L sigmas of the fitted R at each [m]
    %       coverage         the share the fitted R covers, e.g. 0.9
    %       axis_sigma_m     3-by-N axis sigmas sqrt(P_ii) of the fixes [m]
    %       chosen_sigma_m   1-by-3 sigmas of the rounded R [m]
    %       monthly_percent  2-by-12 fixes covered by the fitted (row 1) and
    %                        the rounded (row 2) R, month by month [%]
    %     base_path: path and file name without extension.
    arguments
        fit (1, 1) struct
        base_path (1, 1) string
    end

    STYLE = gnssL1Support.figures.style();
    HEIGHT_CM = 6.5;
    figure_handle = gnssL1Support.figures.create(STYLE.width_cm, HEIGHT_CM, ...
                                                 STYLE.font_size);
    layout = tiledlayout(figure_handle, 1, 3, 'TileSpacing', 'compact', ...
                         'Padding', 'compact');
    panels = gobjects(1, 3);

    % (a) The ladder, with the chosen coverage marked.
    panels(1) = nexttile(layout);
    semilogy(panels(1), 100 * fit.levels, fit.ladder_sigma_m, 'o-', ...
             'LineWidth', 1, 'MarkerSize', 4);
    colororder(panels(1), STYLE.colors(1:3, :));
    xline(panels(1), 100 * fit.coverage, ':', 'Color', STYLE.dark_grey, ...
          'LineWidth', 1);
    xlabel(panels(1), 'fixes covered (%)');
    ylabel(panels(1), '\sigma of the fitted R (m)');
    legend(panels(1), ["x", "y", "z"], 'Location', 'west', 'Box', 'off');

    % (b) Each axis sigma sorted: the share of fixes at or below a value.
    panels(2) = nexttile(layout);
    hold(panels(2), 'on');
    axis_names = ["x", "y", "z"];
    for k = 1:3
        sorted = sort(fit.axis_sigma_m(k, :));
        plot(panels(2), sorted, 100 * (1:numel(sorted)) / numel(sorted), '-', ...
             'Color', STYLE.colors(k, :), 'LineWidth', 1, ...
             'DisplayName', "\sigma_" + axis_names(k));
    end
    xline(panels(2), unique(fit.chosen_sigma_m), '--', 'Color', STYLE.dark_grey, ...
          'HandleVisibility', 'off');
    % Every second decade, from 10 m to 1e9 m, so the log axis is readable.
    SIGMA_TICKS_M = 10.^(1:2:9);
    set(panels(2), 'XScale', 'log', 'XTick', SIGMA_TICKS_M);
    xlabel(panels(2), 'axis sigma of a fix (m)');
    ylabel(panels(2), 'fixes at or below (%)');
    legend(panels(2), 'Location', 'southeast', 'Box', 'off');

    % (c) Month by month, against the chosen coverage.
    panels(3) = nexttile(layout);
    drawMonths(panels(3), fit.monthly_percent, fit.coverage);

    set(panels, 'Box', 'on', 'TickDir', 'out', 'XGrid', 'on', 'YGrid', 'on');
    gnssL1Support.figures.labelPanels(panels);
    gnssL1Support.figures.write(figure_handle, base_path);
end

function drawMonths(panel, monthly_percent, coverage)
    % Grouped bars of each month's coverage, the target as a dotted line.
    style = gnssL1Support.figures.style();
    month_info = gnssL1Support.figures.year.months();
    month_numbers = 1:numel(month_info.names);
    coverage_bars = bar(panel, month_numbers, monthly_percent.', 'grouped', ...
                        'EdgeColor', 'none');
    coverage_bars(1).FaceColor = style.colors(1, :);
    coverage_bars(2).FaceColor = style.colors(2, :);
    yline(panel, 100 * coverage, ':', 'Color', style.dark_grey, 'LineWidth', 1);
    % The usual range around 90%, widened if a month falls outside it, so
    % no bar is ever clipped.
    USUAL_RANGE_PERCENT = [84, 96];
    ylim(panel, [min(USUAL_RANGE_PERCENT(1), floor(min(monthly_percent(:)))), ...
                 max(USUAL_RANGE_PERCENT(2), ceil(max(monthly_percent(:))))]);
    set(panel, 'XTick', month_numbers, ...
        'XTickLabel', extractBefore(month_info.names, 2), 'XTickLabelRotation', 0);
    ylabel(panel, 'fixes covered (%)');
    legend(coverage_bars, ["fitted R", "rounded R"], 'Location', 'northeast', ...
           'Box', 'off');
end
