% Copyright (c) 2026 Andrew Binder

function entries(year_run, base_path)
    % ENTRIES The six upper-triangle entries of P over the year, day by day.
    %   gnssL1Support.figures.year.entries(year, base_path) draws two stacked
    %   panels against the day of 2027 and saves them:
    %     (a) the axis sigmas sqrt(P_ii), daily 5-95% band and median, log
    %     (b) the correlations rho_ij = P_ij / sqrt(P_ii P_jj), daily
    %         median (bands of the three overlap too much to read)
    %   Signed off-diagonal entries spanning decades cannot be read on a log
    %   axis; rho is their scale-free form, P_ij = rho_ij sigma_i sigma_j.
    %
    %   Args:
    %     year_run: the year run (gnssL1Support.loadYear).
    %     base_path: path and file name without extension.
    arguments
        year_run (1, 1) struct
        base_path (1, 1) string
    end

    import gnssL1Support.figures.year.dailyQuantiles
    import gnssL1Support.figures.year.decadeLimits
    import gnssL1Support.figures.year.drawBand
    STYLE = gnssL1Support.figures.style();
    PANEL_SIZE_CM = [STYLE.width_cm, STYLE.panel_height_cm];
    PAIRS = [1 2; 1 3; 2 3];
    panels = gobjects(1, 2);
    all_entries = reshape(year_run.covariance_m2, 9, []);
    sigma_m = gnssL1Support.covariance.axisSigmas(year_run.covariance_m2);

    % (a) The axis sigmas.
    panels(1) = gnssL1Support.figures.createPanel(PANEL_SIZE_CM);
    axis_names = ["x (along)", "y", "z"];
    % sigma_y and sigma_z nearly coincide (medians ~180 m), so z is dashed.
    line_styles = ["-", "-", "--"];
    sigma_bands = cell(1, 3);
    for k = 1:3
        sigma_bands{k} = dailyQuantiles(sigma_m(k, :), year_run.day_of_year, ...
                                        [0.05, 0.5, 0.95]);
        drawBand(panels(1), sigma_bands{k}, STYLE.colors(k, :), ...
                 "\sigma_" + axis_names(k), 'LineStyle', line_styles(k));
    end
    % The axis fits the bands, with one empty decade on top for the legend.
    LEGEND_DECADES = 1;
    sigma_limits = decadeLimits([sigma_bands{:}], LEGEND_DECADES);
    set(panels(1), 'YScale', 'log', 'YLim', sigma_limits, ...
        'YTick', 10.^(log10(sigma_limits(1)):log10(sigma_limits(2))));
    ylabel(panels(1), 'Standard deviation, m');
    legend(panels(1), 'Location', 'north', 'Orientation', 'horizontal');

    % (b) The correlations' daily medians, in the colors after the sigmas'.
    panels(2) = gnssL1Support.figures.createPanel(PANEL_SIZE_CM);
    hold(panels(2), 'on');
    pair_names = ["\rho_{xy}", "\rho_{xz}", "\rho_{yz}"];
    for k = 1:3
        row = PAIRS(k, 1);
        column = PAIRS(k, 2);
        rho = all_entries(sub2ind([3 3], row, column), :) ./ ...
            (sigma_m(row, :) .* sigma_m(column, :));
        median_rho = dailyQuantiles(rho, year_run.day_of_year, 0.5);
        plot(panels(2), median_rho, '-', 'Color', STYLE.colors(k + 3, :), ...
             'LineWidth', 1, 'DisplayName', pair_names(k));
    end
    ylim(panels(2), [-1 1.4]);
    set(panels(2), 'YTick', -1:0.5:1);
    ylabel(panels(2), 'Correlation');
    legend(panels(2), 'Location', 'north', 'Orientation', 'horizontal');

    gnssL1Support.figures.year.finishTimeAxes(panels, max(year_run.day_of_year));
    gnssL1Support.figures.writePanels(panels, base_path, 'AlignPlotAreas', true);
end
