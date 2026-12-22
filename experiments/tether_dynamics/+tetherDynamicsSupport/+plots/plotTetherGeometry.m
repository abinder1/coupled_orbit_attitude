% Copyright (c) 2026 Andrew Binder

function plotTetherGeometry(cases, eta, prop_days, options)
    % PLOTTETHERGEOMETRY Tether motion about its center of mass, by case.
    %   tetherDynamicsSupport.plots.plotTetherGeometry(cases, eta, prop_days,
    %   options) draws, per case, both endpoints relative to the center of mass in
    %   the rotating x-y plane [km], with tether snapshots colored by elapsed time
    %   over prop_days. options.plot_modes.tether_geometry sets the plot mode.
    if string(options.plot_modes.tether_geometry) == "off"
        return
    end
    n_snapshots = 24;
    cmap = coa.figures.palette().sequential;

    fig = coa.figures.create(options.plot_modes.tether_geometry, 'Units', 'inches', ...
                             'Position', [1, 1, 7.0, 3.3], 'Color', 'w');
    tl = tiledlayout(fig, 1, numel(cases), 'TileSpacing', 'compact', ...
                     'Padding', 'compact');

    % Common axis limits so the three panels can be compared directly
    rel = arrayfun(@(c) [c.cw - c.com, c.cm - c.com], cases, 'UniformOutput', false);
    rel = [rel{:}];
    lim = 1.08 * max(abs(rel(1:2, :)), [], 'all');

    handles = gobjects(1, 4);
    for k = 1:numel(cases)
        ax = nexttile(tl);
        hold(ax, 'on');

        rel_cw = cases(k).cw - cases(k).com;
        rel_cm = cases(k).cm - cases(k).com;
        n = size(rel_cw, 2);

        % Tether snapshots, colored by time (the colormap index scales with
        % the fraction of prop_days elapsed)
        for idx = round(linspace(1, n, n_snapshots))
            color = cmap(max(1, ceil(cases(k).t_days(idx) / prop_days * 256)), :);
            plot(ax, [rel_cw(1, idx), rel_cm(1, idx)], ...
                 [rel_cw(2, idx), rel_cm(2, idx)], '-', ...
                 'Color', [color, 0.8], 'LineWidth', 0.6);
        end

        % Endpoint paths and the t = 0 positions
        h_cw = plot(ax, rel_cw(1, :), rel_cw(2, :), '-', ...
                    'Color', [0.15, 0.15, 0.15], 'LineWidth', 0.8);
        h_cm = plot(ax, rel_cm(1, :), rel_cm(2, :), '-', ...
                    'Color', [0.55, 0.55, 0.55], 'LineWidth', 0.8);
        h_cw0 = plot(ax, rel_cw(1, 1), rel_cw(2, 1), 's', 'MarkerSize', 5, ...
                     'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
        h_cm0 = plot(ax, rel_cm(1, 1), rel_cm(2, 1), 'o', 'MarkerSize', 5, ...
                     'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k');
        handles = [h_cw, h_cm, h_cw0, h_cm0];

        axis(ax, 'equal');
        xlim(ax, [-lim, lim]);
        ylim(ax, [-lim, lim]);
        colormap(ax, cmap);
        clim(ax, [0, prop_days]);
        xlabel(ax, '$x - x_{\mathrm{COM}}$ [km]', 'Interpreter', 'latex');
        if k == 1
            ylabel(ax, '$y - y_{\mathrm{COM}}$ [km]', 'Interpreter', 'latex');
        else
            ax.YTickLabel = [];
        end
        title(ax, cases(k).label, 'Interpreter', 'latex', 'FontSize', 9);
    end

    title(tl, sprintf(['Tether Motion About Its Center of Mass ', ...
                       '($\\eta = %.1f$, rotating frame)'], eta), ...
          'Interpreter', 'latex');

    cb = colorbar(ax, 'TickLabelInterpreter', 'latex');
    cb.Layout.Tile = 'east';
    ylabel(cb, 'Elapsed time [days]', 'Interpreter', 'latex');

    names = {'Counterweight path', 'Catch mechanism path', ...
             'Counterweight at $t=0$', 'Catch mechanism at $t=0$'};
    lg = legend(ax, handles, names, ...
                'Interpreter', 'latex', 'Orientation', 'horizontal', 'Box', 'off');
    lg.Layout.Tile = 'south';
    coa.figures.finish(fig, options, 'tether_geometry');
end
