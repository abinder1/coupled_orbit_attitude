% Copyright (c) 2026 Andrew Binder

function coverage(fit, base_path)
    % COVERAGE How much of the year a constant diagonal R covers.
    %   gnssL1Support.figures.year.coverage(fit, base_path) draws three
    %   panels side by side and saves them:
    %     (a) the coverage ladder: the sigmas of the smallest diagonal R
    %         that covers each share of the fixes, log
    %     (b) each axis sigma of the fixes as a cumulative share, with the
    %         rounded R's sigmas as dashed lines
    %     (c) the share of each month's fixes the fitted and rounded R
    %         cover, with the target coverage and the lunar apogees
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
    %       lunar_apogee_et  1-by-A lunar apogee epochs in the year
    %                        (gnssL1Support.lunarApogees) [s, TDB past J2000]
    %     base_path: path and file name without extension.
    arguments
        fit (1, 1) struct
        base_path (1, 1) string
    end

    STYLE = gnssL1Support.figures.style();
    PANEL_SIZE_CM = [STYLE.half_width_cm, STYLE.panel_height_cm];
    panels = gobjects(1, 3);

    % (a) The ladder, with the chosen coverage marked.
    panels(1) = gnssL1Support.figures.createPanel(PANEL_SIZE_CM);
    semilogy(panels(1), 100 * fit.levels, fit.ladder_sigma_m, 'o-', ...
             'LineWidth', 1, 'MarkerSize', 4);
    colororder(panels(1), STYLE.colors(1:3, :));
    xline(panels(1), 100 * fit.coverage, ':', 'Color', STYLE.dark_grey, ...
          'LineWidth', 1);
    % A tick on every decade the sigmas span: MATLAB's own left one tick.
    sigma_range_m = [min(fit.ladder_sigma_m(:)), max(fit.ladder_sigma_m(:))];
    sigma_decades = floor(log10(sigma_range_m(1))):ceil(log10(sigma_range_m(2)));
    set(panels(1), 'YLim', 10.^sigma_decades([1 end]), 'YTick', 10.^sigma_decades);
    xlabel(panels(1), 'Fixes covered, %');
    ylabel(panels(1), 'Standard deviation of fitted R, m');
    legend(panels(1), ["\sigma_x", "\sigma_y", "\sigma_z"], 'Location', 'best');

    % (b) Each axis sigma sorted: the share of fixes at or below a value.
    panels(2) = gnssL1Support.figures.createPanel(PANEL_SIZE_CM);
    hold(panels(2), 'on');
    axis_names = ["x", "y", "z"];
    % sigma_y and sigma_z nearly coincide, so z is dashed.
    line_styles = ["-", "-", "--"];
    for k = 1:3
        sorted = sort(fit.axis_sigma_m(k, :));
        plot(panels(2), sorted, 100 * (1:numel(sorted)) / numel(sorted), ...
             'LineStyle', line_styles(k), 'Color', STYLE.colors(k, :), ...
             'LineWidth', 1, 'DisplayName', "\sigma_" + axis_names(k));
    end
    rounded_lines = xline(panels(2), unique(fit.chosen_sigma_m), '--', ...
                          'Color', STYLE.dark_grey, 'HandleVisibility', 'off');
    rounded_lines(1).HandleVisibility = 'on';
    rounded_lines(1).DisplayName = 'Rounded R';
    % Every second decade, from 10 m to 1e9 m, so the log axis is readable.
    SIGMA_TICKS_M = 10.^(1:2:9);
    set(panels(2), 'XScale', 'log', 'XTick', SIGMA_TICKS_M);
    xlabel(panels(2), 'Standard deviation of a fix, m');
    ylabel(panels(2), 'Fixes at or below, %');
    legend(panels(2), 'Location', 'southeast');

    % (c) Month by month, against the chosen coverage.
    panels(3) = gnssL1Support.figures.createPanel(PANEL_SIZE_CM);
    drawMonths(panels(3), fit.monthly_percent, fit.coverage, fit.lunar_apogee_et);

    set(panels, 'Box', 'on', 'TickDir', 'out', 'XGrid', 'on', 'YGrid', 'on');
    % Month grid lines in (c) would read as more apogees.
    panels(3).XGrid = 'off';
    gnssL1Support.figures.writePanels(panels, base_path);
end

function drawMonths(panel, monthly_percent, coverage, apogee_et)
    % Each month's coverage as dots joined by lines, the target as a dashed
    % line, each lunar apogee as a dotted line. Dots, not bars: bars would
    % have to start at 0% to be honest, which flattens the 88-92%
    % differences this panel is for.
    style = gnssL1Support.figures.style();
    month_info = gnssL1Support.figures.year.months();
    month_numbers = 1:numel(month_info.names);
    hold(panel, 'on');
    markers = ["o", "s"];
    names = ["Fitted R", "Rounded R"];
    for k = 1:2
        plot(panel, month_numbers, monthly_percent(k, :), ['-', char(markers(k))], ...
             'Color', style.colors(k, :), 'MarkerFaceColor', style.colors(k, :), ...
             'LineWidth', 1, 'MarkerSize', 4, 'DisplayName', names(k));
    end
    yline(panel, 100 * coverage, '--', 'Color', style.dark_grey, 'LineWidth', 1.5, ...
          'DisplayName', sprintf('Target, %g%%', 100 * coverage));
    % The apogees, to compare coverage with the Earth-Moon distance; one
    % legend entry for all of them.
    apogee_months = gnssL1Support.figures.year.axisPositions(apogee_et).month;
    apogee_lines = xline(panel, apogee_months, ':', 'Color', style.dark_grey, ...
                         'LineWidth', 1, 'HandleVisibility', 'off');
    apogee_lines(1).HandleVisibility = 'on';
    apogee_lines(1).DisplayName = 'Lunar apogee';
    % The usual range around 90%, widened if a month falls outside it, so
    % no dot is ever clipped; the top holds the legend.
    USUAL_RANGE_PERCENT = [86, 96];
    ylim(panel, [min(USUAL_RANGE_PERCENT(1), floor(min(monthly_percent(:)))), ...
                 max(USUAL_RANGE_PERCENT(2), ceil(max(monthly_percent(:))))]);
    % Every second month: twelve names do not fit half the page.
    set(panel, 'XTick', month_numbers(1:2:end), ...
        'XTickLabel', month_info.names(1:2:end), 'XTickLabelRotation', 0);
    xlim(panel, [0.5, numel(month_numbers) + 0.5]);
    xlabel(panel, 'Month of 2027');
    ylabel(panel, 'Fixes covered, %');
    legend(panel, 'Location', 'north', 'NumColumns', 2);
end
