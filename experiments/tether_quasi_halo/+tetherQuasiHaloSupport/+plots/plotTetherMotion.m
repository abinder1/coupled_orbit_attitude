% Copyright (c) 2026 Andrew Binder

function plotTetherMotion(halo, result, options)
    % PLOTTETHERMOTION Plot the tether's orbit and spin on the quasi-halo.
    %   tetherQuasiHaloSupport.plots.plotTetherMotion(halo, result, options) draws
    %   (a) the center-of-mass path over the whole saved quasi-halo in
    %   pulsating coordinates, (b) body 1 relative to body 2 in rotating x-y
    %   [km] over the first spin period, colored by time [min], (c) the
    %   tether length error from its constant start length [mm], which is
    %   integration error, and (d) the tilt
    %   amplitude out of the x-y plane [deg], the largest tilt within each
    %   spin. (c) and (d) span the run in days.
    if string(options.plot_modes.tether) == "off"
        return
    end

    colors = coa.figures.palette();

    fig = tetherQuasiHaloSupport.plots.newFigure(options, 'tether', [7.0, 5.6]);
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    plotCenterPath(nexttile(layout), halo, result, colors);
    plotOneSpin(nexttile(layout), result, options, colors);

    % (c) Length error. The spring-damper tether is modeled at a constant
    % commanded length (coa.tether.radialTarget), so what remains is the
    % truth propagation's integration error, not stretch.
    length_km = vecnorm(result.tether(1:3, :));
    stretch_axes = nexttile(layout);
    % 1 km = 1e6 mm.
    plot(stretch_axes, result.days, (length_km - length_km(1)) * 1e6, '-', ...
         'Color', colors.series(1, :), 'LineWidth', 1.1);
    xlabel(stretch_axes, 'Time [days]');
    ylabel(stretch_axes, 'Length error [mm]');
    title(stretch_axes, sprintf('(c) Integration error in the %.0f km length', ...
                                length_km(1)), ...
          'FontWeight', 'normal');

    % (d) Tilt out of the x-y plane.
    tilt_axes = nexttile(layout);
    % The tilt oscillates once per spin; plot its per-spin envelope.
    tilt = abs(asind(result.tether(3, :) ./ length_km));
    plot(tilt_axes, result.days, movmax(tilt, [options.samples_per_spin, 0]), '-', ...
         'Color', colors.series(1, :), 'LineWidth', 1.1);
    xlabel(tilt_axes, 'Time [days]');
    ylabel(tilt_axes, ['Tilt amplitude [', char(176), ']']);
    title(tilt_axes, '(d) Tether tilt from the x-y plane', 'FontWeight', 'normal');

    % Left-aligned panel titles; the time axes of (c) and (d) end with the run.
    set(findall(fig, 'Type', 'axes'), 'TitleHorizontalAlignment', 'left');
    set([stretch_axes, tilt_axes], 'XLim', [0, result.days(end)]);

    coa.figures.finish(fig, options, 'tether');
end

function plotCenterPath(ax, halo, result, colors)
    % PLOTCENTERPATH Panel (a): center-of-mass path in pulsating coordinates [d_EM].
    % Drawn over the whole saved quasi-halo, with the run's start and the
    % Moon.
    moon = [1 - halo.mu; 0; 0];
    hold(ax, 'on');
    % The whole saved quasi-halo gives context; a short run is a small arc.
    for k = 1:size(halo.segment_sample_pulsating, 3)
        p = halo.segment_sample_pulsating(1:3, :, k);
        reference = plot3(ax, p(1, :), p(2, :), p(3, :), '-', ...
                          'Color', colors.context, 'LineWidth', 0.6);
    end

    % The run's center of mass, its start, and the Moon.
    center = plot3(ax, result.center(1, :), result.center(2, :), ...
                   result.center(3, :), '-', 'Color', colors.series(1, :), ...
                   'LineWidth', 1.8);
    start = plot3(ax, result.center(1, 1), result.center(2, 1), result.center(3, 1), ...
                  'd', 'MarkerSize', 7, 'MarkerFaceColor', colors.series(2, :), ...
                  'MarkerEdgeColor', 'w');
    moon_marker = plot3(ax, moon(1), moon(2), moon(3), 'o', 'MarkerSize', 7, ...
                        'MarkerFaceColor', colors.secondary, 'MarkerEdgeColor', 'w');

    axis(ax, 'equal');
    view(ax, -37.5, 24);
    xlabel(ax, 'x [d_{EM}]');
    ylabel(ax, 'y [d_{EM}]');
    zlabel(ax, 'z [d_{EM}]');
    title(ax, sprintf('(a) Center-of-mass path, %.3g-day run', result.days(end)), ...
          'FontWeight', 'normal');

    % This legend serves the whole figure, below the tiles.
    key = legend(ax, [reference, center, start, moon_marker], ...
                 {'Quasi-halo', 'Tether center of mass', 'Tether start', 'Moon'}, ...
                 'Orientation', 'horizontal');
    key.Layout.Tile = 'south';
end

function plotOneSpin(ax, result, options, colors)
    % PLOTONESPIN Panel (b): body 1 relative to body 2 over the first spin [km].
    % Rotating x-y, colored by time in minutes: the color gradient shows the
    % spin sense.
    hold(ax, 'on');
    day_s = coa.util.secondsPerDay();
    spin_period_days = 2 * pi / result.config.spin_rate / day_s;
    shown = result.days <= spin_period_days;
    spin_minutes = result.days(shown) * day_s / coa.util.secondsPerMinute();
    tether = result.tether(1:3, shown);

    % Body 1 relative to body 2 in rotating x-y, colored by minutes.
    patch(ax, [tether(1, :), NaN], [tether(2, :), NaN], [spin_minutes, NaN], ...
          'EdgeColor', 'interp', 'FaceColor', 'none', 'LineWidth', 1.1);
    plot(ax, tether(1, 1), tether(2, 1), 'd', 'MarkerSize', 7, ...
         'MarkerFaceColor', colors.series(2, :), 'MarkerEdgeColor', 'w');
    plot(ax, 0, 0, '+', 'Color', colors.secondary, 'MarkerSize', 6);

    colormap(ax, colors.sequential);
    color_bar = colorbar(ax);
    color_bar.Label.String = 'Time [min]';
    axis(ax, 'equal');
    xlabel(ax, 'x_1 - x_2 [km]');
    ylabel(ax, 'y_1 - y_2 [km]');
    title(ax, sprintf('(b) One spin from phase %g%s', ...
                      options.spin_phase_deg, char(176)), 'FontWeight', 'normal');
end
