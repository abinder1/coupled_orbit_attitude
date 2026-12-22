% Copyright (c) 2026 Andrew Binder

function file = gpsSigmaFigure(results, options)
    % GPSSIGMAFIGURE Position 1-sigma history of each GPS noise case.
    %   file = kalmanBucySupport.plots.gpsSigmaFigure(results, options) plots, for
    %   one realization per case (results.cases(k).analysis), the free body's
    %   (body 3) position 1-sigma along rotating x (close to the Earth-Moon
    %   line) and across it (y), with the analytic double-integrator limit
    %   sqrt(P11) of eq:kb-double-integrator dotted, and the tethered body 1
    %   dashed. Writes sigma_history.png and .fig into options.output_folder
    %   and returns the PNG path.
    arguments
        results (1, 1) struct
        options (1, 1) struct
    end

    cases = results.case_info;
    colors = lines(numel(cases));
    fig = figure('Position', [100, 100, 1200, 520], 'Visible', 'off');
    layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
    titles = ["Along the Earth-Moon line (x)", "Across it (y)"];
    for axis_index = 1:2
        ax = nexttile(layout);
        for k = 1:numel(cases)
            analysis = results.cases(k).analysis;
            time = analysis.time_s;
            shown = time >= 1;
            body_3 = analysis.position_sigma_m(6 + axis_index, shown);
            loglog(ax, time(shown), body_3, '-', 'Color', colors(k, :), ...
                   'LineWidth', 1.5, 'DisplayName', cases(k).label + ", body 3");
            hold(ax, 'on');
            loglog(ax, time(shown), analysis.position_sigma_m(axis_index, shown), ...
                   '--', 'Color', colors(k, :), 'HandleVisibility', 'off');
            yline(ax, results.cases(k).steady_sigma_m(axis_index), ':', ...
                  'Color', colors(k, :), 'LineWidth', 1.2, ...
                  'HandleVisibility', 'off');
        end
        grid(ax, 'on');
        xlabel(ax, 'Time [s]');
        title(ax, titles(axis_index));
        if axis_index == 1
            ylabel(ax, 'Position 1\sigma [m]');
            legend(ax, 'Location', 'southwest');
        end
    end
    title(layout, ['One realization: solid body 3 (free), dashed body 1 ', ...
                   '(tethered), dotted analytic steady state of body 3']);
    file = string(fullfile(options.output_folder, "sigma_history.png"));
    exportgraphics(fig, file, 'Resolution', 300);
    savefig(fig, fullfile(options.output_folder, "sigma_history.fig"));
    close(fig);
end
