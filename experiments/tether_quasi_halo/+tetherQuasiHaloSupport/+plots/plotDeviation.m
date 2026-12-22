% Copyright (c) 2026 Andrew Binder

function plotDeviation(halo, result, options)
    % PLOTDEVIATION Plot the tether center of mass deviation from the quasi-halo.
    %   tetherQuasiHaloSupport.plots.plotDeviation(halo, result, options) plots the
    %   center of mass minus the quasi-halo in rotating axes: signed
    %   components (left, linear) and magnitudes (right, logarithmic), for
    %   position [km] and velocity [m/s]. Dotted lines mark quasi-halo patch
    %   epochs, where the reference itself has small jumps.
    if string(options.plot_modes.deviation) == "off"
        return
    end

    colors = tetherQuasiHaloSupport.plots.palette();

    % Patch epochs inside the run, in days from the tether start.
    patch_days = (halo.patch_et_tdb_s - result.start_et) / coa.util.secondsPerDay();
    patch_days = patch_days(patch_days > 0 & patch_days < result.days(end));

    % Row 1 is position [km]; row 2 is velocity, scaled from km/s to m/s.
    scale = [1, coa.util.metersPerKilometer()];
    quantity = ["Position", "Velocity"];
    units = ["km", "m/s"];
    symbols = ["r", "v"];

    fig = tetherQuasiHaloSupport.plots.newFigure(options, 'deviation', [7.0, 4.6]);
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for row = 1:2
        rows = 3 * (row - 1) + (1:3);
        delta = result.deviation(rows, :) * scale(row);

        % Left: signed components on a linear axis.
        ax = nexttile(layout);
        hold(ax, 'on');
        components = gobjects(1, 3);
        for axis_index = 1:3
            components(axis_index) = plot(ax, result.days, delta(axis_index, :), ...
                                          'Color', colors.series(axis_index, :), ...
                                          'LineWidth', 1.1);
        end

        markPatches(ax, patch_days, colors);
        ylabel(ax, sprintf('\\Delta%s [%s]', symbols(row), units(row)));
        title(ax, sprintf('(%s) %s components', char('a' + 2 * (row - 1)), ...
                          quantity(row)), 'FontWeight', 'normal');

        ax = nexttile(layout);
        % The deviation is exactly zero at the start, which a log axis
        % cannot show, so the magnitude starts at the second sample.
        semilogy(ax, result.days(2:end), vecnorm(delta(:, 2:end)), '-', ...
                 'Color', colors.ink, 'LineWidth', 1.1);

        markPatches(ax, patch_days, colors);
        ylabel(ax, sprintf('|\\Delta%s| [%s]', symbols(row), units(row)));
        title(ax, sprintf('(%s) %s magnitude', char('b' + 2 * (row - 1)), ...
                          quantity(row)), 'FontWeight', 'normal');
    end

    % One time label and one legend serve all four tiles.
    xlabel(layout, 'Time from tether start [days]', 'FontName', 'Arial', 'FontSize', 9);
    key = legend(components, {'x (toward Moon)', 'y', 'z'}, ...
                 'Orientation', 'horizontal');
    key.Layout.Tile = 'north';

    set(findall(fig, 'Type', 'axes'), 'TitleHorizontalAlignment', 'left', ...
        'XLim', [0, result.days(end)]);

    tetherQuasiHaloSupport.plots.finishFigure(fig, options, 'deviation');
end

function markPatches(ax, patch_days, colors)
    % Dotted lines at the patch epochs inside the run, if any.
    if ~isempty(patch_days)
        xline(ax, patch_days, ':', 'Color', colors.secondary, 'LineWidth', 0.6);
    end
end
