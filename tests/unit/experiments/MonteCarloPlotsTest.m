% Copyright (c) 2026 Andrew Binder

classdef MonteCarloPlotsTest < matlab.unittest.TestCase
    % Tests for the Monte Carlo plots plotRmse and plotRelativeCorner.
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

    end

    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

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
