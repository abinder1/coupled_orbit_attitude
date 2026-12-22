% Copyright (c) 2026 Andrew Binder

function plotTruthTrajectory(scenario, config, parameters, options)
    % PLOTTRUTHTRAJECTORY Plot the nominal truth paths, range and inbound speed.
    %   tetherFilterSupport.plots.plotTruthTrajectory(scenario, config, ...
    %       parameters, options)
    % The range and inbound speed are payload to catch mechanism. Positions
    % are in km in fixed-scale rotating coordinates.
    import tetherFilterSupport.plots.*
    import coa.util.positionRows
    import coa.util.velocityRows
    if string(options.plot_modes.trajectory) == "off"
        return
    end

    % Sample the truth as densely as the prediction-history plots.
    sample_count = numel(config.measurement_times) * ...
                   options.plot_samples_per_interval + 1;
    sample_time = linspace(0, config.duration, sample_count);
    truth = deval(scenario.truth_solution, sample_time);
    truth = coa.sim.reportingStates(sample_time, truth, parameters);
    time_minutes = tetherFilterSupport.toMinutes(sample_time, config);

    % Payload (body 3) relative to the catch mechanism (body 2), in km and
    % km/s. Inbound speed is minus the range rate, in m/s.
    relative_position = (truth(positionRows(3), :) - truth(positionRows(2), :)) * ...
                        config.length_scale;
    relative_velocity = (truth(velocityRows(3), :) - truth(velocityRows(2), :)) * ...
                        config.length_scale / config.time_scale;
    payload_to_catch_range = vecnorm(relative_position);
    inbound_speed = -sum(relative_position .* relative_velocity, 1) ./ ...
                    payload_to_catch_range * coa.util.metersPerKilometer();

    fig = coa.figures.create(options.plot_modes.trajectory, ...
                             'Name', 'Truth motion and payload range', ...
                             'Color', 'w', 'Position', [60, 60, 1200, 720]);
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', ...
                         'Padding', 'compact');

    trajectory_axes = nexttile(layout, 1, [2, 1]);
    hold(trajectory_axes, 'on');
    colors = coa.figures.palette().series;
    for body = 1:3
        position = truth(positionRows(body), :) * config.length_scale;
        plot3(trajectory_axes, position(1, :), position(2, :), position(3, :), ...
              'Color', colors(body, :), 'LineWidth', 1.2);
    end

    grid(trajectory_axes, 'on');
    axis(trajectory_axes, 'equal');
    view(trajectory_axes, 3);
    xlabel(trajectory_axes, 'X [km]');
    ylabel(trajectory_axes, 'Y [km]');
    zlabel(trajectory_axes, 'Z [km]');
    title(trajectory_axes, 'Truth trajectories in the rotating frame');
    legend(trajectory_axes, options.body_names, 'Location', 'best');

    range_axes = nexttile(layout, 2);
    plot(range_axes, time_minutes, payload_to_catch_range, 'LineWidth', 1.2);
    update_times = tetherFilterSupport.toMinutes(config.measurement_times, config);
    xline(range_axes, update_times, '--', 'Color', [0.65, 0.65, 0.65], ...
          'LineWidth', 0.5, 'HandleVisibility', 'off');
    grid(range_axes, 'on');
    ylabel(range_axes, 'Range |r_3 - r_2| [km]');
    title(range_axes, options.body_names(3) + " to " + options.body_names(2));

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
