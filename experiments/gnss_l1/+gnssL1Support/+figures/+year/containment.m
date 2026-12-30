% Copyright (c) 2026 Andrew Binder

function containment(fixes, sigma_m, base_path)
    % CONTAINMENT The rounded R's ellipse over a sample of fix ellipses, x-y.
    %   gnssL1Support.figures.year.containment(fixes, sigma_m, base_path)
    %   draws the 1-sigma ellipse of every 400th fix on the x-y plane, green
    %   when R covers the fix (gnssL1Support.covariance.covers, all three
    %   axes) and vermilion when it does not, under R's own ellipse, and
    %   saves the figure. x is in km and y in m, so the needles show.
    %
    %   Args:
    %     fixes: 3-by-3-by-N fix covariances in rotating axes [m^2], no NaN.
    %     sigma_m: 1-by-3 sigmas of the diagonal R [m].
    %     base_path: path and file name without extension.
    arguments
        fixes (3, 3, :) double {mustBeFinite}
        sigma_m (1, 3) double {mustBePositive}
        base_path (1, 1) string
    end

    STYLE = gnssL1Support.figures.style();
    % Taller by the legend's row below the axes: no corner of the plot is
    % free of ellipses to hold it.
    HEIGHT_CM = 10;
    EVERY = 400;   % one fix in 400: about 250 ellipses
    MARGIN = 1.6;   % axes reach 1.6 times R's semi-axes
    METERS_PER_KM = 1000;
    shown = 1:EVERY:size(fixes, 3);
    inside = gnssL1Support.covariance.covers(diag(sigma_m.^2), fixes(:, :, shown));

    figure_handle = gnssL1Support.figures.create(STYLE.width_cm, HEIGHT_CM, ...
                                                 STYLE.font_size);
    panel = axes(figure_handle);
    hold(panel, 'on');
    angles = linspace(0, 2 * pi, 361);
    circle = [cos(angles); sin(angles)];

    % Each fix's x-y block mapped through its eigenvectors: its ellipse.
    for k = 1:numel(shown)
        [vectors, values] = eig(fixes(1:2, 1:2, shown(k)), 'vector');
        ellipse_m = vectors * diag(sqrt(values)) * circle;
        color = STYLE.colors(3, :);
        if ~inside(k)
            color = STYLE.colors(2, :);
        end
        plot(panel, ellipse_m(1, :) / METERS_PER_KM, ellipse_m(2, :), '-', ...
             'Color', [color, 0.5], 'LineWidth', 0.5, 'HandleVisibility', 'off');
    end

    % R on top, and stand-in lines so the legend shows both fix colors.
    plot(panel, sigma_m(1) * circle(1, :) / METERS_PER_KM, ...
         sigma_m(2) * circle(2, :), 'k-', 'LineWidth', 1.5);
    plot(panel, nan, nan, '-', 'Color', STYLE.colors(3, :), 'LineWidth', 1.5);
    plot(panel, nan, nan, '-', 'Color', STYLE.colors(2, :), 'LineWidth', 1.5);
    legend(panel, ["Rounded R", "Fix inside R", "Fix not inside R"], ...
           'Location', 'southoutside', 'Orientation', 'horizontal');
    xlim(panel, MARGIN * sigma_m(1) / METERS_PER_KM * [-1 1]);
    ylim(panel, MARGIN * sigma_m(2) * [-1 1]);
    xlabel(panel, 'Position x, km');
    ylabel(panel, 'Position y, m');
    set(panel, 'Box', 'on', 'TickDir', 'out', 'XGrid', 'on', 'YGrid', 'on');
    gnssL1Support.figures.write(figure_handle, base_path);
end
