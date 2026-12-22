% Copyright (c) 2026 Andrew Binder

function plotTrajectoryDifference(config, runs)
    % PLOTTRAJECTORYDIFFERENCE Trajectory and spin drift caused by the correction.
    %   tetherDynamicsSupport.plots.plotTrajectoryDifference(config, runs)
    %   config comes from demoConfig and runs from runCases.
    %   config.plot_modes.trajectory_difference says whether it is drawn,
    %   shown and saved (coa.figures.finish).
    if string(config.plot_modes.trajectory_difference) == "off"
        return
    end
    [uncorrected, critical] = selectedRuns(config, runs);
    style = plotStyle();
    rates = config.length_rate_values_mps;
    colors = lines(numel(rates));

    fig = coa.figures.create(config.plot_modes.trajectory_difference, ...
                             'Name', 'Trajectory difference');
    layout = tiledlayout(2, 2, 'TileSpacing', 'compact');
    title(layout, sprintf('Critically damped minus uncorrected, Ldot = %g m/s', ...
                          config.plot_length_rate_mps));

    nexttile;
    plot(critical.hours, vecnorm(critical.position_1_km - ...
                                 uncorrected.position_1_km), 'LineWidth', 1.4);
    hold on;
    plot(critical.hours, vecnorm(critical.position_2_km - ...
                                 uncorrected.position_2_km), 'LineWidth', 1.4);
    plot(critical.hours, vecnorm(critical.center_km - uncorrected.center_km), ...
         'k', 'LineWidth', 1.4);
    xlabel('time [h]');
    ylabel('position difference [km]');
    title('Mass and center-of-mass position');
    legend('m_1', 'm_2', 'center of mass', 'Location', 'northwest');

    nexttile;
    for r = 1:numel(rates)
        difference = runs.critical{r}.center_km - runs.uncorrected{r}.center_km;
        plot(runs.critical{r}.hours, vecnorm(difference), 'Color', colors(r, :), ...
             'LineWidth', 1.3);
        hold on;
    end
    xlabel('time [h]');
    ylabel('center-of-mass difference [km]');
    title('Center of mass for every Ldot');
    legend(compose('Ldot = %+g m/s', rates), 'Location', 'northwest');

    nexttile;
    plot(uncorrected.hours, uncorrected.spin_ratio, style.uncorrected{:});
    hold on;
    plot(critical.hours, critical.spin_ratio, style.critical{:});
    xlabel('time [h]');
    ylabel('spin rate / prescribed spin');
    title('Inertial spin rate about z');
    legend('no spring/damper', 'critically damped', 'Location', 'best');

    % Angle between the two separation vectors.
    nexttile;
    cosine = sum(critical.separation_km .* uncorrected.separation_km) ./ ...
             (critical.length_km .* uncorrected.length_km);
    plot(critical.hours, acosd(min(1, max(-1, cosine))), 'LineWidth', 1.4);
    xlabel('time [h]');
    ylabel('angle [deg]');
    title('Angle between the two tether directions');
    coa.figures.finish(fig, config, 'trajectory_difference');
end
