% Copyright (c) 2026 Andrew Binder

function plotForces(config, runs)
    % PLOTFORCES Tension, its feedback split, and the size of the correction.
    %   tetherDynamicsSupport.plots.plotForces(config, runs)
    %   config comes from demoConfig and runs from runCases.
    %   config.plot_modes.forces says whether it is drawn, shown and saved
    %   (coa.figures.finish).
    if string(config.plot_modes.forces) == "off"
        return
    end
    [uncorrected, critical] = selectedRuns(config, runs);
    style = plotStyle();
    early = critical.hours <= config.early_hours;
    rates = config.length_rate_values_mps;
    colors = lines(numel(rates));

    fig = coa.figures.create(config.plot_modes.forces, ...
                             'Name', 'Tension and correction');
    layout = tiledlayout(2, 2, 'TileSpacing', 'compact');
    title(layout, sprintf('Prescribed Ldot = %g m/s', config.plot_length_rate_mps));

    nexttile;
    plot(uncorrected.hours(early), uncorrected.tension_mps2(early), ...
         style.uncorrected{:});
    hold on;
    plot(critical.hours(early), critical.tension_mps2(early), style.critical{:});
    xlabel('time [h]');
    ylabel('tension [m/s^2]');
    title('Tension (acceleration along the tether), early');
    legend('no spring/damper', 'critically damped', 'Location', 'best');

    % Tension is positive when it pulls the masses together, so a long tether
    % (e > 0) adds +k e to it; the length then obeys L_ddot = -k e - c e_dot.
    nexttile;
    plot(critical.hours(early), critical.feedforward_mps2(early), 'LineWidth', 1.3);
    hold on;
    plot(critical.hours(early), critical.spring_mps2(early), 'LineWidth', 1.3);
    plot(critical.hours(early), critical.damper_mps2(early), 'LineWidth', 1.3);
    plot(critical.hours(early), critical.tension_mps2(early), 'k', 'LineWidth', 1.6);
    xlabel('time [h]');
    ylabel('[m/s^2]');
    title('Critically damped tension split');
    legend('feedforward', 'spring +k e', 'damper +c e_{dot}', 'total', ...
           'Location', 'best');

    nexttile;
    semilogy(critical.hours, abs(critical.tension_mps2 - uncorrected.tension_mps2), ...
             'Color', style.critical_color, 'LineWidth', 1.4);
    hold on;
    semilogy(critical.hours, abs(critical.tension_mps2), 'k:', 'LineWidth', 1.2);
    xlabel('time [h]');
    ylabel('[m/s^2]');
    title('Full day: |T_{crit} - T_{uncorr}| against |T_{crit}|');
    legend('difference', 'critically damped tension', 'Location', 'best');

    nexttile;
    for r = 1:numel(rates)
        semilogy(runs.critical{r}.hours, abs(runs.critical{r}.correction_mps2), ...
                 'Color', colors(r, :), 'LineWidth', 1.3);
        hold on;
    end
    xlabel('time [h]');
    ylabel('|spring + damper| [m/s^2]');
    title('Feedback effort for every Ldot');
    legend(compose('Ldot = %+g m/s', rates), 'Location', 'northeast');
    coa.figures.finish(fig, config, 'forces');
end
