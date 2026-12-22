% Copyright (c) 2026 Andrew Binder

function plotAnees(monte_carlo, options)
    % PLOTANEES Plot per-body ANEES versus time with its acceptance region.
    %   tetherFilterDemoSupport.plots.plotAnees(monte_carlo, options)
    % Block 1 (the whole state) is reported by reportAnees but not plotted.
    import tetherFilterDemoSupport.plots.*
    if string(options.plot_modes.anees) == "off"
        return
    end
    fig = coa.figures.create(options.plot_modes.anees, 'Name', 'ANEES consistency', ...
                             'Color', 'w');
    body_blocks = 2:numel(monte_carlo.blocks);
    layout = tiledlayout(1, numel(body_blocks), ...
                         'TileSpacing', 'compact', 'Padding', 'compact');
    time = monte_carlo.time_minutes;
    colors = lines(numel(body_blocks));

    for panel = 1:numel(body_blocks)
        b = body_blocks(panel);
        ax = nexttile(layout);
        hold(ax, 'on');

        % Normalize by the block dimension so the expected value is 1.
        dof = monte_carlo.blocks(b).dof;
        lower = monte_carlo.bounds.lower(b) / dof;
        upper = monte_carlo.bounds.upper(b) / dof;
        fill(ax, [time, fliplr(time)], ...
             [lower * ones(size(time)), upper * ones(size(time))], ...
             [0.5, 0.5, 0.5], 'FaceAlpha', 0.2, ...
             'EdgeColor', [0.45, 0.45, 0.45], ...
             'LineWidth', 0.5);

        yline(ax, 1, 'k--');
        plot(ax, time, monte_carlo.anees(:, b) / dof, '-o', ...
             'Color', colors(panel, :), 'LineWidth', 1.1, 'MarkerSize', 3);
        set(ax, 'YScale', 'log');
        grid(ax, 'on');
        title(ax, sprintf('%s (n = %d)', monte_carlo.blocks(b).name, ...
                          monte_carlo.blocks(b).dof));
        ylabel(ax, 'ANEES / n');
    end

    xlabel(layout, 'Time [min]');
    title(layout, ...
          sprintf(['Normalized ANEES over %d runs with %.0f%% acceptance ' ...
                   'region (dashed: expected value 1)'],  ...
                  monte_carlo.run_count, 100 * options.nees_confidence));
    finishFigure(fig, options, 'anees');
end
