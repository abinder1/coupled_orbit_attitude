% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PlotTruthTrajectoryTest < matlab.unittest.TestCase
    % Tests for tetherFilterDemoSupport.plots.plotTruthTrajectory.
    methods (Test)

        function marksMeasurementTimesOnRangePlot(tc)
            % Updates at 0.5 and 1.5 on a 120 s time scale must appear on the range plot
            % as two dashed lines at 1 and 3 minutes, without adding a data line.
            fig = drawTrajectory(tc, (1:18)', 1);

            axes_list = findall(fig, 'Type', 'axes');
            range_ax = axes_list(arrayfun(@(ax) ax.Layout.Tile == 2, axes_list));

            tc.assertNumElements(range_ax, 1);
            markers = findall(range_ax, 'Type', 'constantline');

            tc.assertNumElements(markers, 2);
            tc.verifyEqual(sort([markers.Value]), [1, 3]);
            tc.verifyEqual({markers.LineStyle}, {'--', '--'});
            tc.verifyEqual([markers.LineWidth], [0.5, 0.5]);
            tc.verifyEqual(numel(findall(range_ax, 'Type', 'line')), 1);
        end

        function pulsatingTrajectoryPlotUsesRotatingPositionsAndVelocities(tc)
            % With a growing separation, range and closing speed must equal those
            % computed here in km and m/s from reportingStates (truth in rotating).
            [fig, scenario, config, parameters] = drawTrajectory(tc, (1:18)' / 10, 2);

            axes_list = findall(fig, 'Type', 'axes');
            range_ax = axes_list(arrayfun(@(ax) ax.Layout.Tile == 2, axes_list));
            speed_ax = axes_list(arrayfun(@(ax) ax.Layout.Tile == 4, axes_list));
            times = linspace(0, config.duration, 7);
            samples = deval(scenario.truth_solution, times);
            truth = coa.sim.reportingStates(times, samples, parameters);
            relative_position = (truth(7:9, :) - truth(4:6, :)) * config.length_scale;
            velocity_scale = config.length_scale / config.time_scale;
            relative_velocity = (truth(16:18, :) - truth(13:15, :)) * velocity_scale;
            expected_range = vecnorm(relative_position);
            speed = -sum(relative_position .* relative_velocity, 1) ./ ...
                    expected_range * 1000;
            range_line = findall(range_ax, 'Type', 'line');
            speed_line = findall(speed_ax, 'Type', 'line');

            tc.verifyEqual(range_line.YData, expected_range, 'AbsTol', 1e-12);
            tc.verifyEqual(speed_line.YData, speed, 'AbsTol', 1e-12);
        end

    end
end

function [fig, scenario, config, parameters] = drawTrajectory(tc, state, length_scale)
    % Plot a truth that moves from state at unit rate in every element, with
    % two measurement times, and return the one new figure and the inputs.
    scenario.truth_solution = ode113(@(~, x) ones(size(x)), [0, 2], state);
    config = coa.sim.ScenarioConfig('time_scale', 120, ...
                                    'length_scale', length_scale, ...
                                    'duration_s', 240, ...
                                    'measurement_times', [0.5, 1.5]);
    parameters = struct('ephemeris', struct('moon', @varyingMoon), ...
                        'force', struct('earth_gm', 0.9, 'moon_gm', 0.1));
    options.plot_modes.trajectory = "show";
    options.plot_samples_per_interval = 3;
    options.body_names = ["Body 1", "Body 2", "Body 3"];
    existing = findall(groot, 'Type', 'figure');
    tc.addTeardown(@closeNewFigures, existing);

    tetherFilterDemoSupport.plots.plotTruthTrajectory(scenario, config, ...
                                                      parameters, options);
    fig = setdiff(findall(groot, 'Type', 'figure'), existing);

    tc.assertNumElements(fig, 1);
end

function moon = varyingMoon(time)
    % Moon query whose separation grows linearly: [position, velocity, acceleration].
    moon = [[1 + 0.1 * time; 0; 0], [0.1; 0; 0], zeros(3, 1)];
end
