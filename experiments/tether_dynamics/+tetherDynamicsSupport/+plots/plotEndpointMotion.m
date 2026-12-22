% Copyright (c) 2026 Andrew Binder

function plotEndpointMotion(tether, span_days, options)
    % PLOTENDPOINTMOTION Endpoint paths of one tether, with a zoom.
    %   tetherDynamicsSupport.plots.plotEndpointMotion(tether, span_days,
    %   options) draws both endpoints of one case in the rotating x-y
    %   plane over the first span_days. At full scale the tether
    %   (coa.sim.ScenarioConfig's tether_length_km) is far smaller than the
    %   path, so the left panel shows the whole arc and the right panel zooms
    %   in on the highlighted window, where the spin of the two masses about
    %   their center of mass becomes visible. options.plot_modes.endpoint_motion
    %   says whether it is drawn, shown and saved (coa.figures.finish).
    if string(options.plot_modes.endpoint_motion) == "off"
        return
    end
    zoom_hours = 2;            % Width of the zoomed time window

    % Path colors shared by both panels, from coa.figures.palette: orange for
    % the counterweight (cw) and blue for the catch mechanism (cm). The aqua
    % accent marks the highlight box, the zoom panel's frame and the
    % connectors, so the two panels read as linked.
    series = coa.figures.palette().series;
    colors = struct('cw', series(2, :), 'cm', series(1, :), 'accent', series(3, :));

    % tether is one element of cases; keep the first span_days. Times t are in
    % days, endpoint paths cw and cm are 3 x n [km], and in_zoom flags the
    % samples inside the zoom window.
    keep = tether.t_days <= span_days;
    t = tether.t_days(keep);
    paths = struct('t', t, 'cw', tether.cw(:, keep), 'cm', tether.cm(:, keep), ...
                   'in_zoom', t <= zoom_hours / 24);

    fig = coa.figures.create(options.plot_modes.endpoint_motion, 'Units', 'inches', ...
                             'Position', [1, 1, 7.0, 3.5], 'Color', 'w');
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    [ax1, zoom_box] = plotFullArc(tl, paths, span_days, colors);
    ax2 = plotZoom(tl, paths, zoom_hours, colors);

    title(tl, 'Tether Endpoints in the CR3BP Rotating Frame', ...
          'Interpreter', 'latex');

    % Connector lines from the highlighted box to the zoom panel's corners. They
    % are placed in figure coordinates, so they track the layout at the size the
    % figure is drawn (re-run if the window is resized).
    drawnow;
    p1 = dataToFigure(ax1, zoom_box.x(2:3), zoom_box.y(2:3));
    p2 = dataToFigure(ax2, [1, 1] * min(xlim(ax2)), ylim(ax2));
    for k = 1:2
        annotation(fig, 'line', [p1(1, k), p2(1, k)], [p1(2, k), p2(2, k)], ...
                   'Color', colors.accent, 'LineWidth', 1.2);
    end
    coa.figures.finish(fig, options, 'endpoint_motion');
end

function [ax1, zoom_box] = plotFullArc(tl, paths, span_days, colors)
    % PLOTFULLARC Left panel: both endpoint paths over the whole arc.
    %   [ax1, zoom_box] = plotFullArc(tl, paths, span_days, colors) draws
    %   paths.cw and paths.cm in thousands of km and a translucent box over the
    %   samples flagged paths.in_zoom, in the colors from plotEndpointMotion.
    %   zoom_box.x and zoom_box.y are the box's corners in the panel's data
    %   units.
    scale = 1e3;               % Left panel in thousands of km
    cw = paths.cw;
    cm = paths.cm;
    in_zoom = paths.in_zoom;

    ax1 = nexttile(tl);
    hold(ax1, 'on');
    h_cw = plot(ax1, cw(1, :) / scale, cw(2, :) / scale, '-', ...
                'Color', colors.cw, 'LineWidth', 1.6);
    h_cm = plot(ax1, cm(1, :) / scale, cm(2, :) / scale, '--', ...
                'Color', colors.cm, 'LineWidth', 1.6);
    h_0 = plot(ax1, cw(1, 1) / scale, cw(2, 1) / scale, 'o', 'MarkerSize', 5, ...
               'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
    h_f = plot(ax1, cw(1, end) / scale, cw(2, end) / scale, 's', ...
               'MarkerSize', 5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k');

    % Translucent highlight marking the zoomed region; the zoom panel's frame
    % uses the same accent color so the two read as linked. The box bounds
    % both endpoints over the zoom window, padded by 25%.
    both = [cw(1:2, in_zoom), cm(1:2, in_zoom)] / scale;
    lo = min(both, [], 2);
    hi = max(both, [], 2);
    pad = 0.25 * max(hi - lo);
    box_x = [lo(1) - pad, hi(1) + pad, hi(1) + pad, lo(1) - pad];
    box_y = [lo(2) - pad, lo(2) - pad, hi(2) + pad, hi(2) + pad];
    patch(ax1, box_x, box_y, colors.accent, 'FaceAlpha', 0.25, ...
          'EdgeColor', colors.accent, 'LineWidth', 1.8);
    axis(ax1, 'equal');
    xlabel(ax1, '$x$ [$10^3$ km]', 'Interpreter', 'latex');
    ylabel(ax1, '$y$ [$10^3$ km]', 'Interpreter', 'latex');
    title(ax1, sprintf('Full %g-Day Arc', span_days), 'Interpreter', 'latex');
    legend(ax1, [h_cw, h_cm, h_0, h_f], ...
           {'Counterweight', 'Catch mechanism', '$t = 0$', ...
            sprintf('$t = %g$ d', span_days)}, ...
           'Interpreter', 'latex', 'Location', 'northwest', 'Box', 'off');
    zoom_box = struct('x', box_x, 'y', box_y);
end

function ax2 = plotZoom(tl, paths, zoom_hours, colors)
    % PLOTZOOM Right panel: the first zoom_hours, sampled and colored by time.
    %   ax2 = plotZoom(tl, paths, zoom_hours, colors) draws paths.cw and
    %   paths.cm over the samples flagged paths.in_zoom, relative to the
    %   counterweight's start [km], with the frame in colors.accent.
    n_snapshots = 7;
    cmap = coa.figures.palette().sequential;
    t = paths.t;
    cw = paths.cw;
    cm = paths.cm;
    in_zoom = paths.in_zoom;

    ax2 = nexttile(tl);
    hold(ax2, 'on');
    idx_zoom = find(in_zoom);
    origin = cw(1:2, 1);  % Offsets keep the tick labels short
    cw_z = cw(1:2, :) - origin;
    cm_z = cm(1:2, :) - origin;
    idx_samples = idx_zoom(round(linspace(1, numel(idx_zoom), n_snapshots)));
    plot(ax2, cw_z(1, in_zoom), cw_z(2, in_zoom), '-', ...
         'Color', colors.cw, 'LineWidth', 1.6);
    plot(ax2, cm_z(1, in_zoom), cm_z(2, in_zoom), '-', ...
         'Color', colors.cm, 'LineWidth', 1.6);
    scatter(ax2, cw_z(1, idx_samples), cw_z(2, idx_samples), 28, ...
            t(idx_samples) * 24, 'o', 'filled');
    scatter(ax2, cm_z(1, idx_samples), cm_z(2, idx_samples), 28, ...
            t(idx_samples) * 24, 's', 'filled');
    plot(ax2, 0, 0, 'o', 'MarkerSize', 5, ...
         'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
    axis(ax2, 'equal');
    % Explicit limits leave a small margin of whitespace around the motion
    zoom_pts = [cw_z(:, in_zoom), cm_z(:, in_zoom)];
    zoom_lo = min(zoom_pts, [], 2);
    zoom_hi = max(zoom_pts, [], 2);
    margin = 0.08 * max(zoom_hi - zoom_lo);
    xlim(ax2, [zoom_lo(1) - margin, zoom_hi(1) + margin]);
    ylim(ax2, [zoom_lo(2) - margin, zoom_hi(2) + margin]);
    colormap(ax2, cmap);
    clim(ax2, [0, zoom_hours]);
    % The window is tall and narrow, so thin the x ticks to keep labels legible
    x_step = 200;
    x_lim = xlim(ax2);
    xticks(ax2, x_step * (ceil(x_lim(1) / x_step):floor(x_lim(2) / x_step)));
    ax2.XMinorTick = 'off';
    xtickangle(ax2, 0);
    set(ax2, 'XColor', colors.accent, 'YColor', colors.accent, 'LineWidth', 1.8);
    xlabel(ax2, '$x - x_0$ [km]', 'Interpreter', 'latex');
    ylabel(ax2, '$y - y_0$ [km]', 'Interpreter', 'latex');
    title(ax2, sprintf('Zoom: First %g Hours', zoom_hours), ...
          'Interpreter', 'latex');
    cb = colorbar(ax2);
    cb.Label.String = 'Elapsed time [hours]';
    cb.Label.Interpreter = 'latex';
    cb.TickLabelInterpreter = 'latex';
end

function pts = dataToFigure(ax, x, y)
    % Map data points to normalized figure coordinates, accounting for the
    % smaller plot box that "axis equal" leaves inside the axes position.
    fig = ancestor(ax, 'figure');
    old_units = fig.Units;
    fig.Units = 'pixels';
    fig_size = fig.Position(3:4);
    fig.Units = old_units;

    % Shrink the inner position to the plot box along whichever side has
    % spare room, keeping it centered.
    inner = ax.InnerPosition .* [fig_size, fig_size];
    x_lim = xlim(ax);
    y_lim = ylim(ax);
    data_aspect = diff(y_lim) / diff(x_lim);
    if inner(4) / inner(3) > data_aspect
        box_w = inner(3);
        box_h = box_w * data_aspect;
    else
        box_h = inner(4);
        box_w = box_h / data_aspect;
    end
    box_x0 = inner(1) + (inner(3) - box_w) / 2;
    box_y0 = inner(2) + (inner(4) - box_h) / 2;

    pts = [(box_x0 + (x - x_lim(1)) / diff(x_lim) * box_w) / fig_size(1); ...
           (box_y0 + (y - y_lim(1)) / diff(y_lim) * box_h) / fig_size(2)];
end
