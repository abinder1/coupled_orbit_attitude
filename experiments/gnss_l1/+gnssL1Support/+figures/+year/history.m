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
    import gnssL1Support.figures.year.drawBand
    STYLE = gnssL1Support.figures.style();
    HEIGHT_CM = 17;
    day_count = max(year_run.day_of_year);
    figure_handle = gnssL1Support.figures.create(STYLE.width_cm, HEIGHT_CM, ...
                                                 STYLE.font_size);
    layout = tiledlayout(figure_handle, 4, 1, 'TileSpacing', 'tight', ...
                         'Padding', 'compact');
    panels = gobjects(1, 4);

    % (a) The semi-axes span seven decades, so a log axis.
    panels(1) = nexttile(layout);
    semi_names = ["major (along the Earth line)", "intermediate", "minor"];
    for k = 1:3
        band = dailyQuantiles(principal.semi_axes_m(k, :), year_run.day_of_year, ...
                              [0, 0.5, 1]);
        drawBand(panels(1), band, STYLE.colors(k, :), semi_names(k));
    end
    set(panels(1), 'YScale', 'log', 'YTick', 10.^(1:2:9));
    ylabel(panels(1), '1\sigma semi-axis (m)');
    semi_legend = legend(panels(1), 'Orientation', 'horizontal', 'Box', 'off');
    semi_legend.Layout.Tile = 'north';

    % (b) The tilt: most days stay under a degree, a few samples go far.
    panels(2) = nexttile(layout);
    tilt_band = dailyQuantiles(principal.major_angle_deg, year_run.day_of_year, ...
                               [0.5, 0.95, 1]);
    drawTilt(panels(2), tilt_band);

    % (c) The trackable count and the four a fix needs.
    panels(3) = nexttile(layout);
    band = dailyQuantiles(year_run.satellite_count, year_run.day_of_year, [0, 0.5, 1]);
    drawBand(panels(3), band, STYLE.colors(3, :), 'trackable satellites');
    yline(panels(3), gnssL1Support.studySettings().fix_satellites, ':', ...
          'Color', STYLE.dark_grey, 'LineWidth', 1, 'HandleVisibility', 'off');
    ylabel(panels(3), {'trackable', 'satellites'});

    % (d) The daily share of samples with a fix, the floor rounded to 10%.
    panels(4) = nexttile(layout);
    daily_fix = 100 * accumarray(year_run.day_of_year(:), year_run.has_fix(:), ...
                                 [day_count, 1], @mean).';
    plot(panels(4), 1:day_count, daily_fix, '-', 'Color', STYLE.colors(4, :), ...
         'LineWidth', 1);
    ylim(panels(4), [floor(min(daily_fix) / 10) * 10, 109]);
    set(panels(4), 'YTick', 0:10:100);
    ylabel(panels(4), {'samples with', 'a fix (%)'});

    gnssL1Support.figures.year.finishTimeAxes(panels, day_count);
    gnssL1Support.figures.write(figure_handle, base_path);
end

function drawTilt(panel, band)
    % The daily max as dots, the 95th percentile and median as lines, log.
    style = gnssL1Support.figures.style();
    day_numbers = 1:size(band, 2);
    hold(panel, 'on');
    plot(panel, day_numbers, band(3, :), '.', 'Color', style.colors(2, :), ...
         'MarkerSize', 5, 'DisplayName', 'daily max');
    plot(panel, day_numbers, band(2, :), '-', 'Color', style.colors(5, :), ...
         'LineWidth', 1, 'DisplayName', 'daily 95th percentile');
    plot(panel, day_numbers, band(1, :), '-', 'Color', style.colors(1, :), ...
         'LineWidth', 1, 'DisplayName', 'daily median');
    set(panel, 'YScale', 'log');
    ylim(panel, [0.1, 300]);
    ylabel(panel, {'major axis to', 'Earth line (deg)'});
    legend(panel, 'Location', 'north', 'Orientation', 'horizontal', 'Box', 'off');
end
