% Copyright (c) 2026 Andrew Binder

classdef TetherFilterDemoVisualizationTest < matlab.unittest.TestCase
    methods (TestMethodSetup)

        function addExamplePath(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'experiments', 'tether_filter'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function plotsComponentMagnitudesAndBounds(tc)
            % Check that it plots component magnitudes and bounds.
            import tetherFilterDemoSupport.*
            import tetherFilterDemoSupport.plots.*

            history.time = [0, 1, 1, 2];
            history.position_error = (1:9)' * [-1e4, -1, 0, 1e-5];
            history.velocity_error = (1:9)' * [100, -0.1, 0, -1e-7];
            history.position_sigma = (1:9)' * [100, 1, 0, 1e-4];
            history.velocity_sigma = (1:9)' * [1, 0.1, 0, 1e-6];
            config.time_scale = 60;
            config.measurement_times = 1;
            options.body_names = ["Test body 1", "Test body 2", "Test body 3"];
            options.plot_modes.prediction_history = "show";

            existing = findall(groot, 'Type', 'figure');
            tc.addTeardown(@closeNewFigures, existing);
            plotPredictionHistory(history, config, options);
            figures = setdiff(findall(groot, 'Type', 'figure'), existing);

            tc.assertNumElements(figures, 3);

            for body = 1:3
                fig = figures(strcmp(string({figures.Name}), ...
                                     options.body_names(body) + " error magnitudes"));
                tc.assertNumElements(fig, 1);
                axes_list = findall(fig, 'Type', 'axes');

                tc.assertNumElements(axes_list, 6);

                for ax = reshape(axes_list, 1, [])
                    tile = ax.Layout.Tile;
                    row = 3 * (body - 1) + ceil(tile / 2);

                    if mod(tile, 2) == 1
                        errors = history.position_error(row, :);
                        sigma = history.position_sigma(row, :);
                    else
                        errors = history.velocity_error(row, :);
                        sigma = history.velocity_sigma(row, :);
                    end

                    tc.verifyEqual(ax.XScale, 'linear');
                    tc.verifyEqual(ax.YScale, 'log');
                    lines = findall(ax, 'Type', 'line');

                    tc.assertNumElements(lines, 2);
                    error_line = lines([lines.LineWidth] == 1.1);
                    bound_line = lines([lines.LineWidth] == 0.5);

                    tc.assertNumElements(error_line, 1);
                    tc.assertNumElements(bound_line, 1);
                    tc.verifyEqual(error_line.XData, history.time);
                    tc.verifyEqual(error_line.YData, abs(errors));
                    tc.verifyEqual(bound_line.YData, 3 * sigma);
                    tc.verifyEqual(bound_line.LineStyle, '-');
                    tc.verifyEqual(bound_line.Color, [0.45, 0.45, 0.45]);
                    shade = findall(ax, 'Type', 'patch');

                    tc.assertNumElements(shade, 1);
                    tc.verifyEqual(shade.XData(:)', ...
                                   [history.time, fliplr(history.time)]);
                    tc.verifyEqual(shade.YData(:)', ...
                                   [max(3 * sigma, ax.YLim(1)), ...
                                    ax.YLim(1) * ones(size(history.time))]);
                    tc.verifyEqual(shade.EdgeColor, 'none');
                    tc.verifyLessThanOrEqual(ax.YLim(1), min(abs(errors(errors ~= 0))));
                    tc.verifyGreaterThanOrEqual(ax.YLim(2), max(abs(errors)));
                end
            end
        end

        function disabledHistoryDoesNotCreateFigures(tc)
            % Check that disabled history does not create figures.
            import tetherFilterDemoSupport.*
            import tetherFilterDemoSupport.plots.*

            existing = findall(groot, 'Type', 'figure');
            options.plot_modes.prediction_history = "off";
            plotPredictionHistory(struct(), struct(), options);

            tc.verifyEqual(findall(groot, 'Type', 'figure'), existing);
        end

        function savesAndClosesHistoryFigures(tc)
            % Check that it saves and closes history figures.
            import tetherFilterDemoSupport.*
            import tetherFilterDemoSupport.plots.*

            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            history.time = [0, 1];
            history.position_error = repmat([-2, 1], 9, 1);
            history.velocity_error = repmat([2, -1], 9, 1);
            history.position_sigma = ones(9, 2);
            history.velocity_sigma = ones(9, 2);
            config.time_scale = 60;
            config.measurement_times = 1;
            options.body_names = ["Test body 1", "Test body 2", "Test body 3"];
            options.plot_modes.prediction_history = "save";
            options.plot_output_folder = folder.Folder;
            options.plot_file_format = "png";
            options.plot_resolution = 50;

            existing = findall(groot, 'Type', 'figure');
            tc.addTeardown(@closeNewFigures, existing);
            plotPredictionHistory(history, config, options);

            tc.verifyEqual(findall(groot, 'Type', 'figure'), existing);
            images = dir(fullfile(folder.Folder, 'prediction_history_*.png'));

            tc.assertNumElements(images, 3);
            tc.verifyGreaterThan([images.bytes], 0);
        end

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

        function rmseUsesLogarithmicYAxes(tc)
            % Check that RMSE uses logarithmic y axes.
            import tetherFilterDemoSupport.*
            import tetherFilterDemoSupport.plots.*

            monte_carlo.errors = reshape(1:108, [2, 3, 18]) / 100;
            monte_carlo.covariances = repmat(eye(18), 1, 1, 3);
            monte_carlo.time_minutes = [1, 2, 3];
            monte_carlo.run_count = 2;
            config.length_scale = 2;
            config.time_scale = 4;
            options.body_names = ["A", "B", "C"];
            options.plot_modes.rmse = "show";
            existing = findall(groot, 'Type', 'figure');
            tc.addTeardown(@closeNewFigures, existing);

            tetherFilterDemoSupport.plots.plotRmse(monte_carlo, config, options);
            fig = setdiff(findall(groot, 'Type', 'figure'), existing);

            tc.assertNumElements(fig, 1);
            axes_list = findall(fig, 'Type', 'axes');

            tc.assertNumElements(axes_list, 18);

            for ax = reshape(axes_list, 1, [])
                tile = ax.Layout.Tile;
                row = ceil(tile / 3);
                body = mod(tile - 1, 3) + 1;
                is_velocity = row > 3;
                state = 9 * is_velocity + 3 * (body - 1) + row - 3 * is_velocity;
                scale = config.length_scale;

                if is_velocity
                    scale = scale / config.time_scale * 1000;
                end

                expected_rmse = sqrt(mean(monte_carlo.errors(:, :, state).^2, 1));

                tc.verifyEqual(ax.XScale, 'linear');
                tc.verifyEqual(ax.YScale, 'log');
                lines = findall(ax, 'Type', 'line');

                tc.assertNumElements(lines, 2);
                rmse_line = lines(strcmp({lines.Marker}, 'o'));
                sigma_line = lines(strcmp({lines.LineStyle}, '--'));

                tc.assertNumElements(rmse_line, 1);
                tc.assertNumElements(sigma_line, 1);
                tc.verifyEqual(rmse_line.YData, expected_rmse * scale);
                tc.verifyEqual(sigma_line.YData, ones(1, 3) * scale);
            end
        end

        function relativeCornerUsesMetersPerSecond(tc)
            % Check that relative corner uses meters per second.
            import tetherFilterDemoSupport.*
            import tetherFilterDemoSupport.plots.*

            state = zeros(18, 1);
            state(4) = 1;
            state(14) = 1;
            endpoint.reference_state = state;
            endpoint.covariance = eye(18);
            endpoint.errors = reshape(1:144, [8, 18]) / 100;
            endpoint.label = 'first';
            second = endpoint;
            second.label = 'second';
            monte_carlo.endpoints = [endpoint, second];
            monte_carlo.run_count = 8;
            config.length_scale = 2;
            config.time_scale = 4;
            options.corner_ellipse_sigma = 3;
            options.plot_modes.relative_corner = "show";
            relative = relativeStateDistribution(endpoint, config);
            expected_sigma = sqrt(diag(relative.covariance)) / 1000;
            existing = findall(groot, 'Type', 'figure');
            tc.addTeardown(@closeNewFigures, existing);

            plotRelativeCorner(monte_carlo, config, options);
            figures = setdiff(findall(groot, 'Type', 'figure'), existing);

            tc.assertNumElements(figures, 2);

            for fig = reshape(figures, 1, [])
                axes_list = findall(fig, 'Type', 'axes');
                texts = strings(0);

                for ax = reshape(axes_list, 1, [])
                    texts = [texts; string(ax.XLabel.String(:)); ...
                             string(ax.YLabel.String(:))]; %#ok<AGROW>
                end

                for index = 4:6
                    label = sprintf('\\sigma=%.2g m/s', expected_sigma(index));
                    tc.verifyTrue(any(texts == label));
                end
                tc.verifyFalse(any(contains(texts, 'mm/s')));
            end
        end

    end
end

function closeNewFigures(existing)
    % Close the figures opened since existing was captured.
    close(setdiff(findall(groot, 'Type', 'figure'), existing));
end

function moon = varyingMoon(time)
    % Moon query whose separation grows linearly: [position, velocity, acceleration].
    moon = [[1 + 0.1 * time; 0; 0], [0.1; 0; 0], zeros(3, 1)];
end
