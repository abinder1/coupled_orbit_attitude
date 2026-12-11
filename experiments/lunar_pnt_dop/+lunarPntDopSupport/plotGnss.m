% Copyright (c) 2026 Andrew Binder

function plotGnss(result, options)
    % PLOTGNSS Figures of the multi-GNSS link-budget run.
    %   lunarPntDopSupport.plotGnss(result, options) draws, per
    %   options.plot_modes:
    %     gnss_cn0          GPS C/N0 at L1 range against transmit
    %                       off-boresight angle, per pattern, with the
    %                       swept thresholds;
    %     gnss_availability share of the month with at least 4 tracked
    %                       satellites against threshold (GPS, GPS+Galileo,
    %                       all), with the LuGRE-based points of Sciacca et
    %                       al. (2026) at 51.7 Earth radii;
    %     gnss_dop          median Earth-line and cross-track DOP against
    %                       threshold, GNSS only and with a lunar
    %                       constellation.
    arguments
        result (1, 1) struct
        options (1, 1) struct
    end

    gnss = result.gnss;
    colors = lunarPntDopSupport.palette();
    styles = ["-", "--", ":"];
    thresholds = gnss.cn0_thresholds_dbhz;

    if string(options.plot_modes.gnss_cn0) ~= "off"
        fig = lunarPntDopSupport.newFigure(options, 'gnss_cn0', [5.5, 3.2]);
        ax = axes(fig);
        hold(ax, 'on');
        theta = 0:0.25:90;
        distance_m = 1000 * (1 - options.l1_gamma) * options.distance_km;
        loss_db = 20 * log10(4 * pi * distance_m * gnss.systems(1).frequency_hz / ...
                             gnss.speed_of_light);
        noise_db = 10 * log10(gnss.boltzmann * gnss.system_noise_k);
        for p = 1:numel(gnss.patterns)
            eirp = lunarPntDopSupport.gnssEirp(gnss.systems(1), gnss.patterns(p), ...
                                               gnss, theta);
            plot(ax, theta, eirp - loss_db + gnss.rx_gain_dbi - noise_db, styles(p), ...
                 'Color', colors.series(p, :), 'LineWidth', 1.2, ...
                 'DisplayName', gnss.patterns(p).label);
        end
        for h = 1:numel(thresholds)
            yline(ax, thresholds(h), ':', thresholds(h) + " dB-Hz", 'Color', ...
                  colors.context, 'LabelHorizontalAlignment', 'left', ...
                  'HandleVisibility', 'off', 'FontSize', 7);
        end
        xline(ax, gnss.gps_reference_deg, '-', ['SSV 23.5', char(176)], ...
              'Color', colors.context, 'HandleVisibility', 'off', 'FontSize', 7);
        xlabel(ax, 'GPS transmit off-boresight angle (deg)');
        ylabel(ax, 'C/N0 at L1 (dB-Hz)');
        xlim(ax, [0, 90]);
        ylim(ax, [0, 45]);
        legend(ax, 'Location', 'southwest');
        lunarPntDopSupport.finishFigure(fig, options, 'gnss_cn0');
    end

    if string(options.plot_modes.gnss_availability) ~= "off"
        fig = lunarPntDopSupport.newFigure(options, 'gnss_availability', [5.5, 3.2]);
        ax = axes(fig);
        hold(ax, 'on');
        groups = {1, [1, 3], 1:numel(gnss.systems)};
        group_names = ["GPS", "GPS + Galileo", "all five"];
        for p = 1:numel(gnss.patterns)
            for g = 1:numel(groups)
                counts = squeeze(sum(result.n_visible(p, :, groups{g}, :), 3));
                share = mean(reshape(counts, numel(thresholds), []) >= 4, 2);
                plot(ax, thresholds, 100 * share, styles(p), 'Color', ...
                     colors.series(g, :), 'LineWidth', 1.2, 'Marker', 'o', ...
                     'MarkerSize', 3, 'DisplayName', group_names(g), ...
                     'HandleVisibility', onOff(p == gnss.baseline_pattern));
            end
        end
        % Sciacca et al. (2026), Fig. 7, operation OP5_0 at 51.69 Earth radii,
        % 26 dB-Hz: GPS+Galileo 8.7 %, all constellations (with SBAS) 92.8 %.
        plot(ax, [26, 26], [8.7, 92.8], 'kd', 'MarkerFaceColor', colors.ink, ...
             'MarkerSize', 4, ...
             'DisplayName', 'LuGRE-calibrated, 51.7 R_E (Sciacca 2026)');
        xlabel(ax, 'C/N0 threshold (dB-Hz)');
        ylabel(ax, 'Share of month with \geq4 tracked (%)');
        xlim(ax, [14, 27]);
        ylim(ax, [0, 100]);
        legend(ax, 'Location', 'southwest');
        key = 'solid: IIR-M typical; dashed: IIR-M envelope; dotted: IIR typical';
        title(ax, key, 'FontWeight', 'normal', 'FontSize', 7, ...
              'Color', colors.secondary);
        lunarPntDopSupport.finishFigure(fig, options, 'gnss_availability');
    end

    if string(options.plot_modes.gnss_dop) ~= "off"
        fig = lunarPntDopSupport.newFigure(options, 'gnss_dop', [6.5, 3.0]);
        layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
        p = gnss.baseline_pattern;
        c = numel(options.constellations);              % LCRNS reference 3.1
        j = numel(options.lunar_cutoffs_deg);           % no lunar cutoff
        names = ["all GNSS, one clock", "all GNSS, offset per system", ...
                 "with LCRNS, one clock"];
        metrics = ["radial", "cross"];
        titles = ["Earth/Moon line", "cross-track (rss)"];
        sources = {@(m) result.gnss_cases.gnss_clock.(m)(p, :, :), ...
                   @(m) result.gnss_cases.gnss_isb.(m)(p, :, :), ...
                   @(m) result.combined_cases.combined_clock.(m)(c, j, p, :, :)};
        for t = 1:2
            ax = nexttile(layout);
            hold(ax, 'on');
            for q = 1:numel(sources)
                data = reshape(sources{q}(metrics(t)), numel(thresholds), []);
                plot(ax, thresholds, median(data, 2, 'omitnan'), '-o', 'Color', ...
                     colors.series(q, :), 'LineWidth', 1.2, 'MarkerSize', 3, ...
                     'DisplayName', names(q));
            end
            set(ax, 'YScale', 'log');
            xlabel(ax, 'C/N0 threshold (dB-Hz)');
            ylabel(ax, 'median DOP');
            title(ax, titles(t), 'FontWeight', 'normal', 'FontSize', 9);
            if t == 1
                legend(ax, 'Location', 'east');
            end
        end
        lunarPntDopSupport.finishFigure(fig, options, 'gnss_dop');
    end
end

function value = onOff(flag)
    value = 'off';
    if flag
        value = 'on';
    end
end
