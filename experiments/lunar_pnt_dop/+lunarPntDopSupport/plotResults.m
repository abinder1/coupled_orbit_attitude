% Copyright (c) 2026 Andrew Binder

function plotResults(result, sweep, options)
    % PLOTRESULTS Figures for the L1 lunar-PNT DOP check.
    %   lunarPntDopSupport.plotResults(result, sweep, options) draws, per
    %   options.plot_modes:
    %     sky          lunar satellites seen from L1 over one constellation
    %                  period, as angles from the user-to-Moon axis
    %     in_view      satellites in view against time (baseline cutoffs)
    %     dop_time     Moon-line and cross-track DOP against time
    %     cutoff_sweep median DOP against the assumed lunar cutoff
    %     heuristics   the cone sweep against the closed forms and the
    %                  1/sin(theta), 1/theta^2 heuristics
    arguments
        result (1, 1) struct
        sweep (1, 1) struct
        options (1, 1) struct
    end

    plotSky(result, options);
    plotInView(result, options);
    plotDopTime(result, options);
    plotCutoffSweep(result, options);
    plotHeuristics(result, sweep, options);
end

function plotSky(result, options)
    if string(options.plot_modes.sky) == "off"
        return
    end
    colors = lunarPntDopSupport.palette();
    n_const = numel(result.sky);
    fig = lunarPntDopSupport.newFigure(options, 'sky', [3.3 * n_const, 3.2]);
    layout = tiledlayout(fig, 1, n_const, 'TileSpacing', 'compact');
    for c = 1:n_const
        ax = nexttile(layout);
        hold(ax, 'on');
        sky = result.sky(c);
        x = squeeze(sky.angle_deg(1, :, :));
        y = squeeze(sky.angle_deg(2, :, :));
        plot(ax, x(~sky.visible), y(~sky.visible), '.', 'Color', colors.context, ...
             'MarkerSize', 3, 'DisplayName', 'not visible');
        plot(ax, x(sky.visible), y(sky.visible), '.', 'Color', colors.series(1, :), ...
             'MarkerSize', 4, 'DisplayName', 'visible');
        phi = linspace(0, 2 * pi, 200);
        fill(ax, sky.moon_half_angle_deg * cos(phi), ...
             sky.moon_half_angle_deg * sin(phi), colors.secondary, ...
             'FaceAlpha', 0.35, 'EdgeColor', 'none', 'DisplayName', 'Moon disk');
        axis(ax, 'equal');
        xlabel(ax, 'in-plane angle from Moon [deg]');
        ylabel(ax, 'out-of-plane angle [deg]');
        title(ax, sky.name, 'FontWeight', 'normal', 'Interpreter', 'none');
        if c == 1
            legend(ax, 'Location', 'southoutside');
        end
    end
    lunarPntDopSupport.finishFigure(fig, options, 'sky');
end

function plotInView(result, options)
    if string(options.plot_modes.in_view) == "off"
        return
    end
    colors = lunarPntDopSupport.palette();
    base = options.timeseries;
    days = result.t_s / 86400;
    window = days <= options.plot_window_days;
    fig = lunarPntDopSupport.newFigure(options, 'in_view', [6.5, 2.6]);
    ax = axes(fig);
    hold(ax, 'on');
    for c = 1:numel(options.constellations)
        n = squeeze(result.cases.lunar.n(c, base.lunar_cutoff, base.gps_cutoff, :));
        stairs(ax, days(window), n(window), 'Color', colors.series(c, :), ...
               'DisplayName', options.constellations(c).name);
    end
    n = squeeze(result.cases.gps_clock.n(1, base.lunar_cutoff, base.gps_cutoff, :));
    stairs(ax, days(window), n(window), 'Color', colors.ink, ...
           'DisplayName', sprintf('GPS (24-slot), cutoff %g deg', ...
                                  options.gps_cutoffs_deg(base.gps_cutoff)));
    lunar_cut = options.lunar_cutoffs_deg(base.lunar_cutoff);
    title(ax, sprintf('lunar cutoff %g deg', lunar_cut), 'FontWeight', 'normal');
    xlabel(ax, 'time [days]');
    ylabel(ax, 'satellites in view');
    legend(ax, 'Location', 'northeastoutside', 'Interpreter', 'none');
    lunarPntDopSupport.finishFigure(fig, options, 'in_view');
end

function plotDopTime(result, options)
    if string(options.plot_modes.dop_time) == "off"
        return
    end
    colors = lunarPntDopSupport.palette();
    base = options.timeseries;
    days = result.t_s / 86400;
    window = days <= options.plot_window_days;
    n_const = numel(options.constellations);
    fig = lunarPntDopSupport.newFigure(options, 'dop_time', [7, 2.4 * n_const]);
    layout = tiledlayout(fig, n_const, 2, 'TileSpacing', 'compact');
    cases = ["lunar", "lunar_clock", "combined_clock", "combined_offset"];
    labels = ["lunar, no clock", "lunar, clock", "lunar + GPS, one clock", ...
              "lunar + GPS, clock + offset"];
    line_colors = [colors.series; colors.ink];
    for c = 1:n_const
        for metric = ["radial", "cross"]
            ax = nexttile(layout);
            hold(ax, 'on');
            for q = 1:numel(cases)
                data = result.cases.(cases(q)).(metric);
                values = squeeze(data(c, base.lunar_cutoff, base.gps_cutoff, :));
                semilogy(ax, days(window), values(window), 'Color', ...
                         line_colors(q, :), 'DisplayName', labels(q));
            end
            set(ax, 'YScale', 'log');
            ylabel(ax, metric + " DOP");
            title(ax, options.constellations(c).name + ": " + metric, ...
                  'FontWeight', 'normal', 'Interpreter', 'none');
            if c == n_const
                xlabel(ax, 'time [days]');
            end
            if c == 1 && metric == "radial"
                subtitle(ax, sprintf('lunar cutoff %g deg, GPS cutoff %g deg', ...
                                     options.lunar_cutoffs_deg(base.lunar_cutoff), ...
                                     options.gps_cutoffs_deg(base.gps_cutoff)));
            end
            if c == 1 && metric == "cross"
                legend(ax, 'Location', 'northeastoutside');
            end
        end
    end
    lunarPntDopSupport.finishFigure(fig, options, 'dop_time');
end

function plotCutoffSweep(result, options)
    if string(options.plot_modes.cutoff_sweep) == "off"
        return
    end
    colors = lunarPntDopSupport.palette();
    base = options.baseline;
    cuts = options.lunar_cutoffs_deg;
    shown = isfinite(cuts);
    n_const = numel(options.constellations);
    fig = lunarPntDopSupport.newFigure(options, 'cutoff_sweep', [6.5, 2.4 * n_const]);
    layout = tiledlayout(fig, n_const, 2, 'TileSpacing', 'compact');
    cases = ["lunar", "lunar_clock", "combined_clock"];
    labels = ["lunar, no clock", "lunar, clock", "lunar + GPS, one clock"];
    for c = 1:n_const
        for metric = ["radial", "cross"]
            ax = nexttile(layout);
            hold(ax, 'on');
            for q = 1:numel(cases)
                data = result.cases.(cases(q)).(metric);
                values = squeeze(data(c, :, base.gps_cutoff, :));
                medians = median(values, 2, 'omitnan');
                plot(ax, cuts(shown), medians(shown), 'o-', 'Color', ...
                     colors.series(q, :), 'MarkerSize', 3, 'DisplayName', labels(q));
            end
            set(ax, 'YScale', 'log');
            ylabel(ax, "median " + metric + " DOP");
            title(ax, options.constellations(c).name + ": " + metric, ...
                  'FontWeight', 'normal', 'Interpreter', 'none');
            if c == 1 && metric == "cross"
                legend(ax, 'Location', 'northeastoutside');
            end
        end
    end
    xlabel(layout, 'lunar transmit cutoff, off boresight [deg]');
    title(layout, sprintf('medians over available samples; GPS cutoff %g deg', ...
                          options.gps_cutoffs_deg(base.gps_cutoff)));
    lunarPntDopSupport.finishFigure(fig, options, 'cutoff_sweep');
end

function plotHeuristics(result, sweep, options)
    if string(options.plot_modes.heuristics) == "off"
        return
    end
    colors = lunarPntDopSupport.palette();
    base = options.baseline;
    theta = sweep.theta_deg;
    n = options.cone_sweep.n_sat;
    fig = lunarPntDopSupport.newFigure(options, 'heuristics', [7.5, 2.8]);
    layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');

    % Cross-track, no clock: one axis, scaled by sqrt(n) to compare shapes.
    ax = nexttile(layout);
    hold(ax, 'on');
    loglog(ax, theta, sweep.filled_cross / sqrt(2) * sqrt(n), '-', 'Color', ...
           colors.series(1, :), 'DisplayName', 'filled cone (median)');
    loglog(ax, theta, sweep.ring_cross / sqrt(2) * sqrt(n), '-', 'Color', ...
           colors.series(2, :), 'DisplayName', 'ring + axis');
    loglog(ax, theta, sweep.cross_1_formula * sqrt(n), '--', 'Color', ...
           colors.ink, 'DisplayName', 'closed form');
    loglog(ax, theta, 1 ./ sind(theta), ':', 'Color', colors.secondary, ...
           'DisplayName', '1/sin\theta');
    addSamples(ax, result, options, "lunar", "cross", 1 / sqrt(2), colors);
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xlabel(ax, 'cone half-angle \theta [deg]');
    ylabel(ax, 'cross-track DOP per axis \times \surdn');
    title(ax, 'no clock', 'FontWeight', 'normal');

    % Moon-line (radial), with a clock state.
    ax = nexttile(layout);
    hold(ax, 'on');
    loglog(ax, theta, sweep.filled_radial_clock * sqrt(n), '-', 'Color', ...
           colors.series(1, :), 'DisplayName', 'filled cone (median)');
    loglog(ax, theta, sweep.ring_radial_clock * sqrt(n), '-', 'Color', ...
           colors.series(2, :), 'DisplayName', 'ring + axis');
    loglog(ax, theta, sweep.radial_clock_formula * sqrt(n), '--', 'Color', ...
           colors.ink, 'DisplayName', 'closed form');
    loglog(ax, theta, 1 ./ deg2rad(theta).^2, ':', 'Color', colors.secondary, ...
           'DisplayName', '1/\theta^2');
    addSamples(ax, result, options, "lunar_clock", "radial", 1, colors);
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xlabel(ax, 'cone half-angle \theta [deg]');
    ylabel(ax, 'Moon-line DOP \times \surdn');
    title(ax, 'with clock', 'FontWeight', 'normal');
    legend(ax, 'Location', 'eastoutside');
    lunarPntDopSupport.finishFigure(fig, options, 'heuristics');
end

function addSamples(ax, result, options, case_name, metric, scale, colors)
    % Sampled constellation epochs at options.heuristic_lunar_cutoff (the
    % baseline GPS cutoff does not enter lunar-only cases); theta = widest
    % visible line of sight from the Moon axis.
    base = options.baseline;
    base.lunar_cutoff = options.heuristic_lunar_cutoff;
    for c = 1:size(result.theta_max_deg, 1)
        theta = squeeze(result.theta_max_deg(c, base.lunar_cutoff, :));
        data = result.cases.(case_name);
        values = squeeze(data.(metric)(c, base.lunar_cutoff, base.gps_cutoff, :));
        n = squeeze(data.n(c, base.lunar_cutoff, base.gps_cutoff, :));
        keep = isfinite(values) & isfinite(theta);
        scatter(ax, theta(keep), values(keep) .* sqrt(n(keep)) * scale, 4, ...
                colors.series(c, :), 'filled', 'MarkerFaceAlpha', 0.25, ...
                'DisplayName', result.options.constellations(c).name + " samples");
    end
end
