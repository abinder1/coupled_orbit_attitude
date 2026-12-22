% Copyright (c) 2026 Andrew Binder

function files = makeGpsFigures(results, options)
    % MAKEGPSFIGURES Figures of kalmanBucyGpsCases (300-dpi PNG and .fig).
    %   files = kalmanBucySupport.plots.makeGpsFigures(results, options) writes into
    %   options.output_folder and returns the PNG paths:
    %     errors_<case>  one realization: position error of each body on
    %                    rotating x, y, z against its +/- 1-sigma.
    %     anees          Monte Carlo ANEES per case: full state, and the
    %                    x, y, z position components over the three bodies,
    %                    with two-sided 95% bounds.
    arguments
        results (1, 1) struct
        options (1, 1) struct
    end

    files = strings(0, 1);
    for k = 1:numel(results.case_info)
        files(end + 1) = errorFigure(results, options, k);  %#ok<AGROW>
    end
    files(end + 1) = neesFigure(results, options);
end

function file = errorFigure(results, options, k)
    % Error and +/- 1-sigma per body and axis, log time from 1 s.
    analysis = results.cases(k).analysis;
    time = analysis.time_s;
    shown = time >= 1;
    colors = lines(3);
    axes_names = ["x (along the Earth-Moon line)", "y (across)", "z (across)"];
    fig = figure('Position', [100, 100, 900, 800], 'Visible', 'off');
    layout = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact');
    for axis_index = 1:3
        ax = nexttile(layout);
        for body = 1:3
            row = 3 * (body - 1) + axis_index;
            semilogx(ax, time(shown), analysis.position_error_m(row, shown), ...
                     'Color', colors(body, :), 'DisplayName', ...
                     sprintf('Body %d error', body));
            hold(ax, 'on');
            band = [1; -1] * analysis.position_sigma_m(row, shown);
            semilogx(ax, time(shown), band', '--', 'Color', colors(body, :), ...
                     'HandleVisibility', 'off');
        end
        grid(ax, 'on');
        ylabel(ax, axes_names(axis_index) + " [m]");
        limit = 4 * max(analysis.position_sigma_m(axis_index:3:9, ...
                                                  time >= results.settle_s), [], ...
                        'all');
        ylim(ax, [-limit, limit]);
    end
    xlabel(ax, 'Time [s]');
    legend(nexttile(layout, 1), 'Location', 'northeast');
    title(layout, sprintf('%s: position error (dashed: \\pm1\\sigma)', ...
                          results.case_info(k).label));
    file = saveFigure(fig, options, "errors_" + results.case_info(k).name);
end

function file = neesFigure(results, options)
    % ANEES / dof per case: full state (top) and per rotating axis (bottom).
    cases = numel(results.case_info);
    fig = figure('Position', [100, 100, 1400, 650], 'Visible', 'off');
    layout = tiledlayout(fig, 2, cases, 'TileSpacing', 'compact');
    colors = lines(3);
    for row = 1:2
        for k = 1:cases
            mc = results.monte_carlo(k);
            runs = sum(~isnan(mc.nees(:, end)));
            time = mc.time_s;
            shown = time >= 1;
            ax = nexttile(layout, (row - 1) * cases + k);
            if row == 1
                [lower, upper] = coa.filter.meanChiSquareBounds(runs, 18, 0.95);
                semilogx(ax, time(shown), mean(mc.nees(:, shown), 1, ...
                                               'omitnan') / 18, 'k');
                hold(ax, 'on');
                yline(ax, [lower, upper] / 18, 'k--');
                title(ax, results.case_info(k).label);
            else
                [lower, upper] = coa.filter.meanChiSquareBounds(runs, 3, 0.95);
                names = ["x", "y", "z"];
                for axis_index = 1:3
                    semilogx(ax, time(shown), ...
                             squeeze(mean(mc.axis_nees(:, axis_index, shown), 1, ...
                                          'omitnan')) / 3, ...
                             'Color', colors(axis_index, :), ...
                             'DisplayName', names(axis_index));
                    hold(ax, 'on');
                end
                yline(ax, [lower, upper] / 3, 'k--', 'HandleVisibility', 'off');
                xlabel(ax, 'Time [s]');
                if k == 1
                    legend(ax, 'Location', 'northeast');
                end
            end
            grid(ax, 'on');
            ylim(ax, [0, 2.5]);
            if k == 1
                labels = ["ANEES / dof, full state", "ANEES / dof, per axis"];
                ylabel(ax, labels(row));
            end
        end
    end
    title(layout, sprintf(['Monte Carlo consistency, %d runs per case ', ...
                           '(dashed: 95%% bounds)'], options.monte_carlo_runs));
    file = saveFigure(fig, options, "anees");
end

function file = saveFigure(fig, options, name)
    % 300-dpi PNG plus .fig in the output folder.
    file = string(fullfile(options.output_folder, name + ".png"));
    exportgraphics(fig, file, 'Resolution', 300);
    savefig(fig, fullfile(options.output_folder, name + ".fig"));
    close(fig);
end
