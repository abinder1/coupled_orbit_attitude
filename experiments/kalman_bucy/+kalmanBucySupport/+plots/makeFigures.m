% Copyright (c) 2026 Andrew Binder

function files = makeFigures(results, options)
    % MAKEFIGURES Save the demo figures as 300-dpi PNG and .fig.
    %   files = kalmanBucySupport.plots.makeFigures(results, options) writes into
    %   options.output_folder and returns the PNG paths. results holds the
    %   fields kalmanBucyDemo builds: scenario, analysis (single run),
    %   comparison (transient and steady tables), monte_carlo and
    %   steady_sigma_m.
    arguments
        results (1, 1) struct
        options (1, 1) struct
    end

    files = strings(0, 1);
    files(end + 1) = errorFigure(results, options, "position");
    files(end + 1) = errorFigure(results, options, "velocity");
    files(end + 1) = transientFigure(results, options);
    files(end + 1) = workPrecisionFigure(results, options, "transient");
    files(end + 1) = workPrecisionFigure(results, options, "steady");
    files(end + 1) = innovationFigure(results, options);
    if isfield(results, 'monte_carlo')
        files(end + 1) = neesFigure(results, options);
    end
end

function file = errorFigure(results, options, kind)
    % |error| and the 3-sigma envelope per body and axis, log-log in time.
    analysis = results.analysis;
    if kind == "position"
        errors = abs(analysis.position_error_m);
        sigmas = analysis.position_sigma_m;
        unit = 'm';
    else
        errors = abs(analysis.velocity_error_mm_s);
        sigmas = analysis.velocity_sigma_mm_s;
        unit = 'mm/s';
    end
    time = analysis.time_s;
    shown = time > 0;
    fig = figure('Name', char(kind + " errors"), 'Position', [100, 100, 1100, 800], ...
                 'Visible', 'off');
    layout = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact');
    axes_names = 'xyz';
    for body = 1:3
        for axis_index = 1:3
            row = 3 * (body - 1) + axis_index;
            ax = nexttile(layout);
            loglog(ax, time(shown), errors(row, shown), 'Color', [0.2, 0.4, 0.8]);
            hold(ax, 'on');
            loglog(ax, time(shown), 3 * sigmas(row, shown), 'k-', 'LineWidth', 1.2);
            switch_color = [0.8, 0.3, 0.1];
            switch_time = results.switch_time_s * [1, 1];
            line(ax, switch_time, ylim(ax), 'Color', switch_color, ...
                 'LineStyle', ':');
            grid(ax, 'on');
            title(ax, sprintf('Body %d, %s', body, axes_names(axis_index)));
            if body == 3
                xlabel(ax, 'Time [s]');
            end
            if axis_index == 1
                ylabel(ax, sprintf('|error| [%s]', unit));
            end
        end
    end
    legend(nexttile(layout, 1), {'|error|', '3\sigma', 'solver switch'}, ...
           'Location', 'southwest');
    title(layout, sprintf('Kalman-Bucy %s errors (one run)', kind));
    file = saveFigure(fig, options, kind + "_errors");
end

function file = transientFigure(results, options)
    % RSS position sigma through the transient: both reference forms, the
    % R / t asymptote of pure measurement accumulation, and the switch.
    reference = results.comparison.transient.Properties.UserData;
    time = reference.times_s;
    meters = results.scenario.length_km * 1e3;
    fig = figure('Name', 'transient sigma', 'Position', [100, 100, 800, 550], ...
                 'Visible', 'off');
    ax = axes(fig);
    colors = lines(3);
    shown = time > 0;
    for body = 1:3
        rows = coa.util.positionRows(body);
        sigma = rssSigma(reference.reference.covariances, rows) * meters;
        check = rssSigma(reference.check.covariances, rows) * meters;
        loglog(ax, time(shown), sigma(shown), '-', 'Color', colors(body, :), ...
               'LineWidth', 1.5, 'DisplayName', sprintf('Body %d, information', body));
        hold(ax, 'on');
        loglog(ax, time(shown), check(shown), '--', 'Color', colors(body, :), ...
               'DisplayName', sprintf('Body %d, covariance', body));
    end
    density = results.scenario.noise_density(1) * meters^2 * results.scenario.time_s;
    loglog(ax, time(shown), sqrt(3 * density ./ time(shown)), 'k:', ...
           'DisplayName', 'sqrt(3 R / t), measurement only');
    xline(ax, results.switch_time_s, ':', 'solver switch', 'Color', [0.8, 0.3, 0.1], ...
          'HandleVisibility', 'off');
    grid(ax, 'on');
    xlabel(ax, 'Time [s]');
    ylabel(ax, 'RSS position 1\sigma [m]');
    legend(ax, 'Location', 'southwest');
    title(ax, 'Transient: position uncertainty collapse');
    file = saveFigure(fig, options, "transient_sigma");
end

function file = workPrecisionFigure(results, options, arc)
    % Dynamics evaluations and wall time against accuracy, one line per
    % method: ODE methods over the RelTol sweep, fixed-step methods over the
    % step sweep. Failed runs are left out (the report lists them).
    table_ = results.comparison.(arc);
    ok = table_.status == "ok";
    fig = figure('Name', arc + " work precision", 'Position', [100, 100, 1200, 500], ...
                 'Visible', 'off');
    layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
    methods = unique(table_(:, {'form', 'solver'}), 'rows', 'stable');
    colors = lines(4);
    forms = ["covariance", "information", "square_root", "hamiltonian"];
    for panel = 1:2
        ax = nexttile(layout);
        for m = 1:height(methods)
            rows = ok & table_.form == methods.form(m) & ...
                   table_.solver == methods.solver(m);
            if ~any(rows)
                continue
            end
            if panel == 1
                cost = table_.fevals(rows);
            else
                cost = table_.seconds(rows);
            end
            error_sigma = max(table_.position_error_sigma(rows), 1e-12);
            [style, color] = lineStyle(methods.form(m), methods.solver(m), ...
                                       forms, colors);
            loglog(ax, error_sigma, cost, style, 'Color', color, 'LineWidth', 1.3, ...
                   'MarkerSize', 7, 'DisplayName', ...
                   strrep(methods.form(m) + " " + methods.solver(m), "_", " "));
            hold(ax, 'on');
        end
        grid(ax, 'on');
        xlabel(ax, 'Max position difference from reference [\sigma]');
        if panel == 1
            ylabel(ax, 'Dynamics evaluations');
        else
            ylabel(ax, 'Wall time [s]');
        end
    end
    legend(nexttile(layout, 1), 'Location', 'eastoutside');
    if arc == "transient"
        span = sprintf('0-%g s, from the 100 km prior', options.transient_window_s);
    else
        span = sprintf('%g-%g s', options.transient_window_s, ...
                       options.transient_window_s + options.steady_window_s);
    end
    title(layout, sprintf('Work-precision, %s arc (%s)', arc, span));
    file = saveFigure(fig, options, arc + "_work_precision");
end

function [style, color] = lineStyle(form, solver, forms, colors)
    % One color per covariance form; solid ode45, dashed ode15s; fixed-step
    % methods in black (split step) and gray (Euler-Maruyama).
    switch form
        case "split step"
            style = '-p';
            color = [0, 0, 0];
        case "Euler-Maruyama"
            style = '-h';
            color = [0.5, 0.5, 0.5];
        otherwise
            color = colors(forms == form, :);
            if solver == "ode15s"
                style = '--s';
            else
                style = '-o';
            end
    end
end

function file = innovationFigure(results, options)
    % Normalized innovation increments: histogram against N(0, 1), and the
    % autocorrelation at lags 1-10 with the 2/sqrt(count) white-noise band.
    analysis = results.analysis;
    stats = analysis.innovation_stats;
    settled = analysis.time_s(1:end - 1) >= results.settle_s;
    values = analysis.innovation(:, settled);
    fig = figure('Name', 'innovations', 'Position', [100, 100, 1000, 420], ...
                 'Visible', 'off');
    layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
    ax = nexttile(layout);
    histogram(ax, values(:), 60, 'Normalization', 'pdf', ...
              'FaceColor', [0.6, 0.7, 0.9]);
    hold(ax, 'on');
    grid_ = linspace(-4.5, 4.5, 200);
    plot(ax, grid_, exp(-grid_.^2 / 2) / sqrt(2 * pi), 'k-', 'LineWidth', 1.5);
    xlabel(ax, '(dz - h dt) / sqrt(R dt)');
    ylabel(ax, 'Density');
    legend(ax, {'increments', 'N(0, 1)'});
    title(ax, sprintf('Mean %.3f, variance %.3f', stats.mean, stats.variance));
    ax = nexttile(layout);
    stem(ax, 1:10, stats.autocorrelation, 'filled');
    band = 2 / sqrt(size(values, 2));
    yline(ax, [-band, band], 'k:');
    grid(ax, 'on');
    xlabel(ax, 'Lag [record intervals]');
    ylabel(ax, 'Autocorrelation');
    title(ax, 'Whiteness (dotted: 95% band per axis)');
    title(layout, sprintf('Innovations after %g s (one run, 9 axes)', ...
                          results.settle_s));
    file = saveFigure(fig, options, "innovations");
end

function file = neesFigure(results, options)
    % Monte Carlo average NEES over time with two-sided 95% bounds.
    mc = results.monte_carlo;
    runs = sum(~isnan(mc.nees(:, end)));
    time = mc.time_s;
    shown = time > 0;
    fig = figure('Name', 'ANEES', 'Position', [100, 100, 1000, 700], ...
                 'Visible', 'off');
    layout = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact');
    ax = nexttile(layout);
    [lower, upper] = coa.filter.meanChiSquareBounds(runs, 18, 0.95);
    semilogx(ax, time(shown), mean(mc.nees(:, shown), 1, 'omitnan') / 18, ...
             'LineWidth', 1.2);
    hold(ax, 'on');
    yline(ax, [lower, upper] / 18, 'k--');
    yline(ax, 1, 'k:');
    ylabel(ax, 'ANEES / dof, full state');
    grid(ax, 'on');
    ax = nexttile(layout);
    [lower, upper] = coa.filter.meanChiSquareBounds(runs, 3, 0.95);
    for body = 1:3
        semilogx(ax, time(shown), squeeze(mean(mc.body_nees(:, body, shown), 1, ...
                                               'omitnan')) / 3, ...
                 'DisplayName', sprintf('Body %d position', body));
        hold(ax, 'on');
    end
    yline(ax, [lower, upper] / 3, 'k--', 'HandleVisibility', 'off');
    grid(ax, 'on');
    xlabel(ax, 'Time [s]');
    ylabel(ax, 'ANEES / dof');
    legend(ax, 'Location', 'northeast');
    title(layout, sprintf('Monte Carlo consistency, %d runs (dashed: 95%% bounds)', ...
                          runs));
    file = saveFigure(fig, options, "anees");
end

function sigma = rssSigma(covariances, rows)
    % RSS 1-sigma of the selected rows at every output.
    sigma = zeros(1, size(covariances, 3));
    for k = 1:size(covariances, 3)
        sigma(k) = sqrt(trace(covariances(rows, rows, k)));
    end
end

function file = saveFigure(fig, options, name)
    % 300-dpi PNG plus .fig in the output folder.
    file = string(fullfile(options.output_folder, name + ".png"));
    exportgraphics(fig, file, 'Resolution', 300);
    savefig(fig, fullfile(options.output_folder, name + ".fig"));
    close(fig);
end
