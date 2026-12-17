% Copyright (c) 2026 Andrew Binder

classdef PlotPredictionHistoryTest < matlab.unittest.TestCase
    % Tests for tetherFilterDemoSupport.plots.plotPredictionHistory.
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

        function disabledHistoryDoesNotCreateFigures(tc)
            % Check that disabled history does not create figures.
            import tetherFilterDemoSupport.*
            import tetherFilterDemoSupport.plots.*

            existing = findall(groot, 'Type', 'figure');
            options.plot_modes.prediction_history = "off";
            plotPredictionHistory(struct(), struct(), options);

            tc.verifyEqual(findall(groot, 'Type', 'figure'), existing);
        end

    end

    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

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

    end
end
