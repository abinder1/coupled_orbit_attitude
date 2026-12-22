% Copyright (c) 2026 Andrew Binder

function plotQuasiHalo(halo, result, options)
    % PLOTQUASIHALO Plot the DE440 quasi-halo in four views.
    %   tetherQuasiHaloSupport.plots.plotQuasiHalo(halo, result, options) draws the
    %   saved segments in pulsating coordinates (lengths in instantaneous
    %   Earth-Moon distances): a 3-D view and the x-y, x-z and y-z
    %   projections. The retained revolutions are colored by days from the
    %   retained perigee; padding revolutions are dashed gray. Patch points,
    %   the Moon and the tether start (result.reference(:, 1)) are marked.
    if string(options.plot_modes.quasi_halo) == "off"
        return
    end

    % Sample positions, and each sample's days from the retained perigee for
    % the color scale.
    colors = tetherQuasiHaloSupport.plots.palette();
    position = halo.segment_sample_pulsating(1:3, :, :);
    days = (halo.segment_sample_et_tdb_s - halo.perigee_et_tdb_s) / ...
           coa.util.secondsPerDay();
    % Segment k runs from patch k to k + 1, so the retained segments end
    % one before the last retained patch.
    retained = halo.retained_first_patch:halo.retained_last_patch - 1;
    day_limits = [min(days(:, retained), [], 'all'), max(days(:, retained), [], 'all')];

    % Markers: the Moon at (1 - mu, 0, 0) in pulsating coordinates, and the
    % tether's start on the quasi-halo.
    moon = [1 - halo.mu; 0; 0];
    start = result.reference(1:3, 1);

    % One tile per view: 3-D, then the x-y, x-z and y-z projections.
    fig = tetherQuasiHaloSupport.plots.newFigure(options, 'quasi_halo', [7.0, 6.0]);
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    views = {[-37.5, 24], [0, 90], [0, 0], [90, 0]};
    names = ["(a) Three-dimensional view", "(b) x-y projection", ...
             "(c) x-z projection", "(d) y-z projection"];
    for tile = 1:4
        ax = nexttile(layout);
        hold(ax, 'on');
        drawSegments(ax, position, days, retained, colors);
        plot3(ax, moon(1), moon(2), moon(3), 'o', 'MarkerSize', 7, ...
              'MarkerFaceColor', colors.secondary, 'MarkerEdgeColor', 'w');
        plot3(ax, start(1), start(2), start(3), 'd', 'MarkerSize', 7, ...
              'MarkerFaceColor', colors.series(2, :), 'MarkerEdgeColor', 'w');

        % Shared color scale and equal axes, then this tile's view.
        colormap(ax, colors.sequential);
        clim(ax, day_limits);
        axis(ax, 'equal');
        view(ax, views{tile});
        xlabel(ax, 'x [d_{EM}]');
        ylabel(ax, 'y [d_{EM}]');
        zlabel(ax, 'z [d_{EM}]');
        title(ax, names(tile), 'FontWeight', 'normal');
        ax.TitleHorizontalAlignment = 'left';
    end

    % One colorbar and one legend serve all four tiles.
    color_bar = colorbar(ax);
    color_bar.Layout.Tile = 'east';
    color_bar.Label.String = 'Days from retained perigee';
    addLegend(ax, colors);

    tetherQuasiHaloSupport.plots.finishFigure(fig, options, 'quasi_halo');
end

function drawSegments(ax, position, days_from_perigee, retained, colors)
    % DRAWSEGMENTS Draw every saved segment and its patch point.
    % position is [3 x samples x segments] pulsating [d_EM];
    % days_from_perigee is [samples x segments]; retained lists the retained
    % segment indices. Retained revolutions are colored by time;
    % padding revolutions are dashed gray.
    for k = 1:size(position, 3)
        p = position(:, :, k);
        if ismember(k, retained)
            % A patch with interpolated edge color draws a time-colored line.
            patch(ax, [p(1, :), NaN], [p(2, :), NaN], [p(3, :), NaN], ...
                  [days_from_perigee(:, k).', NaN], 'EdgeColor', 'interp', ...
                  'FaceColor', 'none', 'LineWidth', 1.1);
        else
            plot3(ax, p(1, :), p(2, :), p(3, :), '--', ...
                  'Color', colors.context, 'LineWidth', 0.7);
        end
    end

    % Patch points are each segment's first sample.
    patches = squeeze(position(:, 1, :));
    plot3(ax, patches(1, :), patches(2, :), patches(3, :), 'o', ...
          'MarkerSize', 3, 'MarkerFaceColor', colors.ink, ...
          'MarkerEdgeColor', 'none');
end

function addLegend(ax, colors)
    % ADDLEGEND Legend for all four tiles, below them.
    % Invisible NaN lines drawn in ax stand in for each element.
    blue = colors.series(1, :);
    proxies = [plot(ax, NaN, NaN, '-', 'Color', blue, 'LineWidth', 1.1), ...
               plot(ax, NaN, NaN, '--', 'Color', colors.context, 'LineWidth', 0.7), ...
               plot(ax, NaN, NaN, 'o', 'MarkerSize', 3, ...
                    'MarkerFaceColor', colors.ink, 'MarkerEdgeColor', 'none'), ...
               plot(ax, NaN, NaN, 'o', 'MarkerSize', 7, ...
                    'MarkerFaceColor', colors.secondary, 'MarkerEdgeColor', 'w'), ...
               plot(ax, NaN, NaN, 'd', 'MarkerSize', 7, ...
                    'MarkerFaceColor', colors.series(2, :), 'MarkerEdgeColor', 'w')];

    key = legend(ax, proxies, {'Retained revolutions', 'Padding revolutions', ...
                               'Patch points', 'Moon', 'Tether start'}, ...
                 'Orientation', 'horizontal', 'NumColumns', 5);
    key.Layout.Tile = 'south';
end
