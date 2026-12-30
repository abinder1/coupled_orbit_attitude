% Copyright (c) 2026 Andrew Binder

function history(year_run, principal, base_path)
    % HISTORY The year of fixes day by day: shape, tilt, satellites, fix share.
    %   gnssL1Support.figures.year.history(year, principal, base_path) draws
    %   four stacked panels against the day of 2027 and saves them:
    %     (a) the three 1-sigma semi-axes, daily min to max band and median
    %     (b) the major axis's angle to the Earth line: daily median, 95th
    %         percentile and max
    %     (c) the trackable count, daily min to max band and median, with
    %         the four satellites a fix needs
    %     (d) the share of each day's samples that have a fix
    %
    %   Args:
    %     year_run: the year run (gnssL1Support.loadYear).
    %     principal: its semi-axes and tilt (covariance.principalAxes).
    %     base_path: path and file name without extension.
    arguments
        year_run (1, 1) struct
        principal (1, 1) struct
        base_path (1, 1) string
    end

    import gnssL1Support.figures.year.dailyQuantiles
    import gnssL1Support.figures.year.decadeLimits
    import gnssL1Support.figures.year.drawBand
    STYLE = gnssL1Support.figures.style();
    % Panel a carries a legend and seven decades, so it is tallest; the
    % rest are short so all four and the caption fit one page.
    TALL_PANEL_CM = [STYLE.width_cm, 6.5];
    PANEL_SIZE_CM = [STYLE.width_cm, 4.5];
    day_count = max(year_run.day_of_year);
    panels = gobjects(1, 4);

    % (a) The semi-axes span seven decades, so a log axis.
    panels(1) = gnssL1Support.figures.createPanel(TALL_PANEL_CM);
    semi_names = ["Major", "Intermediate", "Minor"];
    semi_bands = cell(1, 3);
    for k = 1:3
        semi_bands{k} = dailyQuantiles(principal.semi_axes_m(k, :), ...
                                       year_run.day_of_year, [0, 0.5, 1]);
        drawBand(panels(1), semi_bands{k}, STYLE.colors(k, :), semi_names(k));
    end
    % The axis fits the bands, with one empty decade on top for the legend.
    LEGEND_DECADES = 1;
    semi_limits = decadeLimits([semi_bands{:}], LEGEND_DECADES);
    set(panels(1), 'YScale', 'log', 'YLim', semi_limits, ...
        'YTick', 10.^(log10(semi_limits(1)):2:log10(semi_limits(2))));
    ylabel(panels(1), '1\sigma semi-axis, m');
    legend(panels(1), 'Location', 'north', 'Orientation', 'horizontal');

    % (b) The tilt: most days stay under a degree, a few samples go far.
    panels(2) = gnssL1Support.figures.createPanel(PANEL_SIZE_CM);
    tilt_band = dailyQuantiles(principal.major_angle_deg, year_run.day_of_year, ...
                               [0.5, 0.95, 1]);
    drawTilt(panels(2), tilt_band);

    % (c) The trackable count and the four a fix needs.
    panels(3) = gnssL1Support.figures.createPanel(PANEL_SIZE_CM);
    band = dailyQuantiles(year_run.satellite_count, year_run.day_of_year, [0, 0.5, 1]);
    drawBand(panels(3), band, STYLE.colors(3, :), 'Trackable satellites');
    yline(panels(3), gnssL1Support.studySettings().fix_satellites, ':', ...
          'Color', STYLE.dark_grey, 'LineWidth', 1, 'HandleVisibility', 'off');
    % A tick every second satellite, up to the busiest day.
    COUNT_TICK_STEP = 2;
    count_top = COUNT_TICK_STEP * ceil(max(band(3, :)) / COUNT_TICK_STEP);
    set(panels(3), 'YLim', [0, count_top], 'YTick', 0:COUNT_TICK_STEP:count_top);
    ylabel(panels(3), {'Trackable', 'satellites'});

    % (d) The daily share of samples with a fix, the floor rounded to 10%.
    panels(4) = gnssL1Support.figures.createPanel(PANEL_SIZE_CM);
    daily_fix = 100 * accumarray(year_run.day_of_year(:), year_run.has_fix(:), ...
                                 [day_count, 1], @mean).';
    plot(panels(4), 1:day_count, daily_fix, '-', 'Color', STYLE.colors(4, :), ...
         'LineWidth', 1);
    ylim(panels(4), [floor(min(daily_fix) / 10) * 10, 100]);
    set(panels(4), 'YTick', 0:10:100);
    ylabel(panels(4), {'Samples with', 'a fix, %'});

    gnssL1Support.figures.year.finishTimeAxes(panels, day_count);
    gnssL1Support.figures.writePanels(panels, base_path, 'AlignPlotAreas', true);
end

function drawTilt(panel, band)
    % The daily max as dots, the 95th percentile and median as lines, log.
    style = gnssL1Support.figures.style();
    day_numbers = 1:size(band, 2);
    hold(panel, 'on');
    plot(panel, day_numbers, band(3, :), '.', 'Color', style.colors(2, :), ...
         'MarkerSize', 5, 'DisplayName', 'Daily maximum');
    plot(panel, day_numbers, band(2, :), '-', 'Color', style.colors(5, :), ...
         'LineWidth', 1, 'DisplayName', 'Daily 95th percentile');
    plot(panel, day_numbers, band(1, :), '-', 'Color', style.colors(1, :), ...
         'LineWidth', 1, 'DisplayName', 'Daily median');
    set(panel, 'YScale', 'log');
    % An angle between two lines is at most 90 deg. The daily medians stay
    % above 0.1 deg, so the bottom decade is left empty for the legend.
    MAX_ANGLE_DEG = 90;
    MIN_ANGLE_DEG = 0.01;  % a decade below the lowest daily median
    ylim(panel, [MIN_ANGLE_DEG, MAX_ANGLE_DEG]);
    set(panel, 'YTick', [10.^(log10(MIN_ANGLE_DEG):1), MAX_ANGLE_DEG]);
    ylabel(panel, {'Major axis to', 'Earth line, deg'});
    legend(panel, 'Location', 'south', 'Orientation', 'horizontal');
end
