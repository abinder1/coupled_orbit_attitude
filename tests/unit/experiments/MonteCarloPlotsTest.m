% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        MonteCarloPlotsTest < matlab.unittest.TestCase
    % Tests for the Monte Carlo plots tetherFilterDemoSupport.plots.plotRmse and
    % tetherFilterDemoSupport.plots.plotRelativeCorner.
    methods (Test)

        function rmseUsesLogarithmicYAxes(tc)
            % Each of the 18 log-scale tiles must plot its state's RMSE over runs and
            % the predicted sigma from the covariance, in km or m/s, computed here.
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
                plotted_lines = findall(ax, 'Type', 'line');

                tc.assertNumElements(plotted_lines, 2);
                rmse_line = plotted_lines(strcmp({plotted_lines.Marker}, 'o'));
                sigma_line = plotted_lines(strcmp({plotted_lines.LineStyle}, '--'));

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
            % relativeStateDistribution gives velocity in mm/s, so each velocity label
            % must show that sigma divided by 1000 in m/s, and no label may say mm/s.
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

                for velocity_row = 4:6
                    label = sprintf('\\sigma=%.2g m/s', expected_sigma(velocity_row));
                    tc.verifyTrue(any(texts == label));
                end
                tc.verifyFalse(any(contains(texts, 'mm/s')));
            end
        end

    end
end
