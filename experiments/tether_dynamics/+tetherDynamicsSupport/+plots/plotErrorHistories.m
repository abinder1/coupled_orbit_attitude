% Copyright (c) 2026 Andrew Binder

function plotErrorHistories(config, problem, runs)
    % PLOTERRORHISTORIES Length and rate errors of both tethers versus theory.
    %   tetherDynamicsSupport.plots.plotErrorHistories(config, problem, runs)
    %   config comes from demoConfig (its plot_modes.error_histories sets the
    %   plot mode), problem from makeProblem and runs from runCases.
    if string(config.plot_modes.error_histories) == "off"
        return
    end
    [uncorrected, critical] = selectedRuns(config, runs);
    style = plotStyle();
    early = critical.hours <= config.early_hours;
    rates = config.length_rate_values_mps;
    colors = lines(numel(rates));

    fig = coa.figures.create(config.plot_modes.error_histories, ...
                             'Name', 'Length and rate error');
    layout = tiledlayout(2, 2, 'TileSpacing', 'compact');
    title(layout, sprintf('Prescribed Ldot = %g m/s (initial error %g km, %g m/s)', ...
                          config.plot_length_rate_mps, ...
                          config.initial_length_error_km, ...
                          config.initial_length_rate_error_mps));

    nexttile;
    plot(uncorrected.hours(early), uncorrected.length_error_m(early), ...
         style.uncorrected{:});
    hold on;
    plot(critical.hours(early), critical.length_error_m(early), style.critical{:});
    theory = tetherDynamicsSupport.theoryError(critical, ...
                                               problem.omega_n_per_s);
    plot(critical.hours(early), theory(early), style.theory{:});
    xlabel('time [h]');
    ylabel('L - L_{ref} [m]');
    title('Length error, early (dots: exact theory)');
    legend('no spring/damper', 'critically damped', 'theory', ...
           'Location', 'east');

    nexttile;
    plot(uncorrected.hours(early), uncorrected.rate_error_mps(early), ...
         style.uncorrected{:});
    hold on;
    plot(critical.hours(early), critical.rate_error_mps(early), style.critical{:});
    xlabel('time [h]');
    ylabel('Ldot - Ldot_{ref} [m/s]');
    title('Length-rate error, early');

    nexttile;
    for r = 1:numel(rates)
        semilogy(runs.uncorrected{r}.hours, abs(runs.uncorrected{r}.length_error_m), ...
                 '--', 'Color', colors(r, :));
        hold on;
        semilogy(runs.critical{r}.hours, abs(runs.critical{r}.length_error_m), ...
                 'Color', colors(r, :), 'LineWidth', 1.4);
    end
    yline(config.settle_tolerance_m, ':', 'tolerance');
    ylim([1e-6, 1e5]);
    xlabel('time [h]');
    ylabel('|L - L_{ref}| [m]');
    title('Length error, full day (dashed: no spring/damper)');
    colormap(gca, colors);
    colorbar('Ticks', linspace(0, 1, numel(rates)), ...
             'TickLabels', compose('%+g', rates));

    % Reference length in km: L_0 + Ldot t.
    nexttile;
    reference = problem.length * config.length_scale + ...
                config.plot_length_rate_mps / coa.util.metersPerKilometer() * ...
                critical.hours * coa.util.secondsPerHour();
    plot(critical.hours, reference, 'k:', 'LineWidth', 1.5);
    hold on;
    plot(uncorrected.hours, uncorrected.length_km, style.uncorrected{:});
    plot(critical.hours, critical.length_km, style.critical{:});
    xlabel('time [h]');
    ylabel('separation [km]');
    title('Tether length against the prescription');
    legend('L_{ref}(t)', 'no spring/damper', 'critically damped', ...
           'Location', 'northwest');
    coa.figures.finish(fig, config, 'error_histories');
end
