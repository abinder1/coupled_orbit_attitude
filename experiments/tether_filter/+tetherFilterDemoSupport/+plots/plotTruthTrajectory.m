% Copyright (c) 2026 Andrew Binder

function plotTruthTrajectory(scenario, config, ephemeris, options)
    % PLOTTRUTHTRAJECTORY Plot the nominal truth paths, range and inbound speed.
    % The range and inbound speed are payload to catch mechanism. Positions
    % are in km in fixed-scale rotating coordinates.
    import tetherFilterDemoSupport.plots.*
    if string(options.plot_modes.trajectory) == "off"
        return
    end

    % Sample the truth as densely as the prediction-history plots.
    sample_count = numel(config.measurement_times) * ...
                   options.plot_samples_per_interval + 1;
    sample_time = linspace(0, config.duration, sample_count);
    truth = deval(scenario.truth_solution, sample_time);
    truth = coa.sim.reportingStates(sample_time, truth, ephemeris);
    position = truth(coa.util.positionRows(), :) * config.length_scale;
    velocity = truth(coa.util.velocityRows(), :) * config.length_scale / ...
               config.time_scale;
    time_minutes = sample_time * config.time_scale / 60;

    % Payload (rows 7-9) relative to the catch mechanism (rows 4-6). Inbound
    % speed is minus the range rate, in m/s.
    relative_position = position(7:9, :) - position(4:6, :);
    relative_velocity = velocity(7:9, :) - velocity(4:6, :);
    payload_to_catch_range = vecnorm(relative_position);
    inbound_speed = -sum(relative_position .* relative_velocity, 1) ./ ...
                    payload_to_catch_range * 1000;

    fig = newFigure(options, 'trajectory', 'Name', ...
                    'Truth motion and payload range', 'Color', ...
                    'w', ...
                    'Position', [60, 60, 1200, 720]);
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', ...
                         'Padding', 'compact');

    trajectory_axes = nexttile(layout, 1, [2, 1]);
    hold(trajectory_axes, 'on');
    colors = lines(3);
    bodies = {1:3, 4:6, 7:9};
    names = ["Counterweight (m1)", "Catch mechanism (m2)", ...
             "Payload (m3)"];
    for body = 1:numel(bodies)
        rows = bodies{body};
        plot3(trajectory_axes, position(rows(1), :), position(rows(2), :), ...
              position(rows(3), :), 'Color', colors(body, :), ...
              'LineWidth', 1.2);
    end

    grid(trajectory_axes, 'on');
    axis(trajectory_axes, 'equal');
    view(trajectory_axes, 3);
    xlabel(trajectory_axes, 'X [km]');
    ylabel(trajectory_axes, 'Y [km]');
    zlabel(trajectory_axes, 'Z [km]');
    title(trajectory_axes, 'Truth trajectories in the rotating frame');
    legend(trajectory_axes, names, 'Location', 'best');

    range_axes = nexttile(layout, 2);
    plot(range_axes, time_minutes, payload_to_catch_range, 'LineWidth', 1.2);
    update_times = config.measurement_times * config.time_scale / 60;
    xline(range_axes, update_times, '--', 'Color', [0.65, 0.65, 0.65], ...
          'LineWidth', 0.5, 'HandleVisibility', 'off');
    grid(range_axes, 'on');
    ylabel(range_axes, 'Range |r_3 - r_2| [km]');
    title(range_axes, 'Payload (m3) to catch mechanism (m2)');

    speed_axes = nexttile(layout, 4);
    plot(speed_axes, time_minutes, inbound_speed, 'LineWidth', 1.2);
    yline(speed_axes, 0, 'k-', 'HandleVisibility', 'off');
    grid(speed_axes, 'on');
    xlabel(speed_axes, 'Time [min]');
    ylabel(speed_axes, 'Inbound speed [m/s]');
    title(speed_axes, 'Positive when closing');

    sgtitle(layout, 'Truth motion and payload-to-catch range history');
    finishFigure(fig, options, 'trajectory');
end
