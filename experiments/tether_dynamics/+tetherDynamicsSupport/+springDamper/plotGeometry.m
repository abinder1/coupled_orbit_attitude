% Copyright (c) 2026 Andrew Binder

function plotGeometry(config, runs)
    % PLOTGEOMETRY Separation vector in the x-y plane of the rotating frame.
    %   tetherDynamicsSupport.springDamper.plotGeometry(config, runs)
    %   config comes from demoConfig and runs from runCases.
    [uncorrected, critical, ~] = selectedRuns(config, runs);
    style = plotStyle();
    early = critical.hours <= config.early_hours;
    angle = linspace(0, 2 * pi, 361);
    reference_km = config.tether_length_km;

    % Left: the first early_hours; right: the last early_hours.
    figure('Name', 'Separation vector geometry');
    layout = tiledlayout(1, 2, 'TileSpacing', 'compact');
    title(layout, sprintf('Prescribed Ldot = %g m/s', config.plot_length_rate_mps));

    nexttile;
    plot(reference_km * cos(angle), reference_km * sin(angle), 'k:', ...
         'LineWidth', 1.2);
    hold on;
    plot(uncorrected.separation_km(1, early), uncorrected.separation_km(2, early), ...
         style.uncorrected{:});
    plot(critical.separation_km(1, early), critical.separation_km(2, early), ...
         style.critical{:});
    plot(uncorrected.separation_km(1, 1), uncorrected.separation_km(2, 1), ...
         'ko', 'MarkerFaceColor', 'k');
    axis equal;
    xlabel('x [km]');
    ylabel('y [km]');
    title(sprintf('First %g h (dotted: L_0)', config.early_hours));
    legend('L_0 circle', 'no spring/damper', 'critically damped', 'start', ...
           'Location', 'northeast');
    grid on;

    nexttile;
    late = critical.hours >= config.duration_s / 3600 - config.early_hours;
    plot(uncorrected.separation_km(1, late), uncorrected.separation_km(2, late), ...
         style.uncorrected{:});
    hold on;
    plot(critical.separation_km(1, late), critical.separation_km(2, late), ...
         style.critical{:});
    plot(reference_km * cos(angle), reference_km * sin(angle), 'k:', ...
         'LineWidth', 1.2);
    axis equal;
    xlabel('x [km]');
    ylabel('y [km]');
    title(sprintf('Last %g h (dotted: L_0, not L_{ref}(t))', config.early_hours));
    grid on;
end
