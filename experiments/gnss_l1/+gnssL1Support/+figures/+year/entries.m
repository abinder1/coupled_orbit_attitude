% Copyright (c) 2026 Andrew Binder

function entries(year_run, base_path)
    % ENTRIES The six upper-triangle entries of P over the year, day by day.
    %   gnssL1Support.figures.year.entries(year, base_path) draws two stacked
    %   panels against the day of 2027 and saves them:
    %     (a) the axis sigmas sqrt(P_ii), daily 5-95% band and median, log
    %     (b) the correlations rho_ij = P_ij / sqrt(P_ii P_jj), daily
    %         25-75% band and median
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
    import gnssL1Support.figures.year.drawBand
    STYLE = gnssL1Support.figures.style();
    HEIGHT_CM = 11;
    PAIRS = [1 2; 1 3; 2 3];
    figure_handle = gnssL1Support.figures.create(STYLE.width_cm, HEIGHT_CM, ...
                                                 STYLE.font_size);
    layout = tiledlayout(figure_handle, 2, 1, 'TileSpacing', 'tight', ...
                         'Padding', 'compact');
    panels = gobjects(1, 2);
    all_entries = reshape(year_run.covariance_m2, 9, []);
    sigma_m = gnssL1Support.covariance.axisSigmas(year_run.covariance_m2);

    % (a) The axis sigmas.
    panels(1) = nexttile(layout);
    axis_names = ["x (along)", "y", "z"];
    for k = 1:3
        band = dailyQuantiles(sigma_m(k, :), year_run.day_of_year, [0.05, 0.5, 0.95]);
        drawBand(panels(1), band, STYLE.colors(k, :), "\sigma_" + axis_names(k));
    end
    set(panels(1), 'YScale', 'log', 'YTick', 10.^(1:7));
    ylim(panels(1), [10, 1e7]);
    ylabel(panels(1), {'axis sigma (m),', 'daily 5-95%'});
    legend(panels(1), 'Location', 'north', 'Orientation', 'horizontal', 'Box', 'off');

    % (b) The correlations, in the colors after the sigmas'.
    panels(2) = nexttile(layout);
    pair_names = ["\rho_{xy}", "\rho_{xz}", "\rho_{yz}"];
    for k = 1:3
        row = PAIRS(k, 1);
        column = PAIRS(k, 2);
        rho = all_entries(sub2ind([3 3], row, column), :) ./ ...
            (sigma_m(row, :) .* sigma_m(column, :));
        band = dailyQuantiles(rho, year_run.day_of_year, [0.25, 0.5, 0.75]);
        drawBand(panels(2), band, STYLE.colors(k + 3, :), pair_names(k));
    end
    ylim(panels(2), [-1 1.4]);
    set(panels(2), 'YTick', -1:0.5:1);
    ylabel(panels(2), {'correlation,', 'daily 25-75%'});
    legend(panels(2), 'Location', 'north', 'Orientation', 'horizontal', 'Box', 'off');

    gnssL1Support.figures.year.finishTimeAxes(panels, max(year_run.day_of_year));
    gnssL1Support.figures.write(figure_handle, base_path);
end
