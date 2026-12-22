% Copyright (c) 2026 Andrew Binder

function plotHaloContext(cases, halo_xyz, mu, l_star, options)
    % PLOTHALOCONTEXT Tether center of mass along the halo orbit.
    %   tetherDynamicsSupport.plots.plotHaloContext(cases, halo_xyz,
    %   mu, l_star, options) draws the halo orbit (3 x n [km]), each case's center
    %   of mass, the start and the Moon in thousands of km.
    %   options.plot_modes.halo_context says whether it is drawn,
    %   shown and saved (coa.figures.finish).
    if string(options.plot_modes.halo_context) == "off"
        return
    end
    scale = 1e3;  % Plot in thousands of km

    fig = coa.figures.create(options.plot_modes.halo_context, 'Units', 'inches', ...
                             'Position', [1, 1, 5.5, 4.6], 'Color', 'w');
    ax = axes(fig);
    hold(ax, 'on');

    plot3(ax, halo_xyz(1, :) / scale, halo_xyz(2, :) / scale, ...
          halo_xyz(3, :) / scale, '-', 'Color', [0.6, 0.6, 0.6], 'LineWidth', 1.2, ...
          'DisplayName', 'Halo orbit');

    % The center-of-mass paths nearly coincide; thinner lines drawn on top keep
    % all three visible.
    widths = linspace(4, 1.2, numel(cases));

    for k = 1:numel(cases)
        com = cases(k).com / scale;
        plot3(ax, com(1, :), com(2, :), com(3, :), '-', ...
              'Color', cases(k).color, 'LineWidth', widths(k), ...
              'DisplayName', cases(k).label);
    end

    % All cases share the start; the Moon sits at x = 1 - mu.
    com_0 = cases(1).com(:, 1) / scale;
    scatter3(ax, com_0(1), com_0(2), com_0(3), 40, 'k', 'filled', 'o', ...
             'DisplayName', 'Start');
    scatter3(ax, (1 - mu) * l_star / scale, 0, 0, 160, [0.45, 0.45, 0.45], ...
             'filled', 'DisplayName', 'Moon');

    axis(ax, 'equal');
    view(ax, 3);
    xlabel(ax, '$x$ [$10^3$ km]', 'Interpreter', 'latex');
    ylabel(ax, '$y$ [$10^3$ km]', 'Interpreter', 'latex');
    zlabel(ax, '$z$ [$10^3$ km]', 'Interpreter', 'latex');
    title(ax, 'Tether Center of Mass Along the Halo Orbit', 'Interpreter', 'latex');
    legend(ax, 'Interpreter', 'latex', 'Location', 'northeast', 'Box', 'off');
    coa.figures.finish(fig, options, 'halo_context');
end
