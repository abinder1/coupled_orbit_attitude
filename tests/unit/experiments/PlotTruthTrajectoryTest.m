% Copyright (c) 2026 Andrew Binder

classdef PlotTruthTrajectoryTest < matlab.unittest.TestCase
    % Tests for tetherFilterDemoSupport.plots.plotTruthTrajectory.
    methods (TestMethodSetup)

        function addExamplePath(tc)
            % Put the code under test and the shared test helpers on the path.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'experiments', 'tether_filter'));
            addpath(fullfile(root, 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function marksMeasurementTimesOnRangePlot(tc)
            % Check that it marks measurement times on range plot.
            import tetherFilterDemoSupport.*
            import tetherFilterDemoSupport.plots.*

            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            addpath(fullfile(root, 'toolbox'));
            state = (1:18)';
            scenario.truth_solution = ode113(@(~, x) ones(size(x)), [0, 2], state);
            config = coa.sim.ScenarioConfig('time_scale', 120, 'length_scale', 1, ...
                                            'duration_s', 240, ...
                                            'measurement_times', [0.5, 1.5]);
            parameters = struct('ephemeris', struct('moon', @varyingMoon), ...
                                'force', struct('earth_gm', 0.9, 'moon_gm', 0.1));
            options.plot_modes.trajectory = "show";
            options.plot_samples_per_interval = 3;
            existing = findall(groot, 'Type', 'figure');
            tc.addTeardown(@closeNewFigures, existing);

            plotTruthTrajectory(scenario, config, parameters, options);
            fig = setdiff(findall(groot, 'Type', 'figure'), existing);

            tc.assertNumElements(fig, 1);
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
            % Check that pulsating trajectory plot uses rotating positions and
            % velocities.
            import tetherFilterDemoSupport.*
            import tetherFilterDemoSupport.plots.*

            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            addpath(fullfile(root, 'toolbox'));
            state = (1:18)' / 10;
            scenario.truth_solution = ode113(@(~, x) ones(size(x)), [0, 2], state);
            config = coa.sim.ScenarioConfig('time_scale', 120, 'length_scale', 2, ...
                                            'duration_s', 240, ...
                                            'measurement_times', [0.5, 1.5]);
            parameters = struct('ephemeris', struct('moon', @varyingMoon), ...
                                'force', struct('earth_gm', 0.9, 'moon_gm', 0.1));
            options.plot_modes.trajectory = "show";
            options.plot_samples_per_interval = 3;
            existing = findall(groot, 'Type', 'figure');
            tc.addTeardown(@closeNewFigures, existing);
            plotTruthTrajectory(scenario, config, parameters, options);
            fig = setdiff(findall(groot, 'Type', 'figure'), existing);

            tc.assertNumElements(fig, 1);
            axes_list = findall(fig, 'Type', 'axes');
            range_ax = axes_list(arrayfun(@(ax) ax.Layout.Tile == 2, axes_list));
            speed_ax = axes_list(arrayfun(@(ax) ax.Layout.Tile == 4, axes_list));
            times = linspace(0, config.duration, 7);
            samples = deval(scenario.truth_solution, times);
            truth = coa.sim.reportingStates(times, samples, parameters);
            relative_position = (truth(7:9, :) - truth(4:6, :)) * config.length_scale;
            velocity_scale = config.length_scale / config.time_scale;
            relative_velocity = (truth(16:18, :) - truth(13:15, :)) * velocity_scale;
            range = vecnorm(relative_position);
            speed = -sum(relative_position .* relative_velocity, 1) ./ range * 1000;
            range_line = findall(range_ax, 'Type', 'line');
            speed_line = findall(speed_ax, 'Type', 'line');

            tc.verifyEqual(range_line.YData, range, 'AbsTol', 1e-12);
            tc.verifyEqual(speed_line.YData, speed, 'AbsTol', 1e-12);
        end

    end
end

function moon = varyingMoon(time)
    % Moon query whose separation grows linearly: [position, velocity, acceleration].
    moon = [[1 + 0.1 * time; 0; 0], [0.1; 0; 0], zeros(3, 1)];
end
