% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        MonteCarloPlotsTest < matlab.unittest.TestCase
    % Tests for the Monte Carlo plots tetherFilterSupport.plots.plotRmse,
    % plotMeasurementHistory and plotRelativeCorner.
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
            existing = watchFigures(tc);

            tetherFilterSupport.plots.plotRmse(monte_carlo, config, options);
            fig = newFigures(existing);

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

        function measurementHistorySaysWhereSigmaIsFloored(tc)
            % Of the three DSN range-rate sigmas below, one falls under a tenth
            % of its sensor sigma, and the figure must count it; without one the
            % title is a single line.
            update = struct('residual', [0; 0; 0], ...
                            'residual_covariance', diag([1, 0.25, 0.001]), ...
                            'noise_chol', eye(3));
            monte_carlo = struct('reference_updates', update, ...
                                 'residuals', zeros(2, 1, 3), ...
                                 'time_minutes', 1, 'run_count', 2);
            config = struct('measurement_sensors', "dsn_range_rate");
            options = struct('residual_sigma_floor', 0.1, ...
                             'plot_modes', struct('residuals', "show"));

            shown_title = residualTitle(tc, monte_carlo, config, options);
            tc.verifyNumElements(shown_title, 2);
            tc.verifySubstring(shown_title(2), '0.1 of the sensor');
            tc.verifySubstring(shown_title(2), '1 of 3');

            monte_carlo.reference_updates.residual_covariance = eye(3);
            tc.verifyNumElements(residualTitle(tc, monte_carlo, config, options), 1);
        end

        function rmsePlotsOneUpdate(tc)
            % With one update, each tile holds one point per line; a transposed
            % RMSE would broadcast to 18 lines.
            monte_carlo.errors = reshape(1:36, [2, 1, 18]) / 100;
            monte_carlo.covariances = eye(18);
            monte_carlo.time_minutes = 1;
            monte_carlo.run_count = 2;
            config = struct('length_scale', 2, 'time_scale', 4);
            options.body_names = ["A", "B", "C"];
            options.plot_modes.rmse = "show";
            existing = watchFigures(tc);

            tetherFilterSupport.plots.plotRmse(monte_carlo, config, options);

            rmse_lines = findall(newFigures(existing), 'Type', 'line', 'Marker', 'o');
            plotted = sort(cell2mat(get(rmse_lines, 'YData')));
            speed_scale = config.length_scale / config.time_scale * 1000;
            scale = [config.length_scale * ones(1, 9), speed_scale * ones(1, 9)];
            expected = sqrt(mean(reshape(monte_carlo.errors, 2, 18).^2, 1)) .* scale;
            % The legend adds one more line without data to the 18 tiles.
            tc.verifyEqual(plotted(isfinite(plotted)), sort(expected)');
        end

    end

    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function relativeCornerUsesMetersPerSecond(tc)
            % relativeStateDistribution gives velocity in mm/s, so each velocity label
            % must show that sigma divided by 1000 in m/s, and no label may say mm/s.
            import tetherFilterSupport.*
            import tetherFilterSupport.plots.*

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
            existing = watchFigures(tc);

            plotRelativeCorner(monte_carlo, config, options);
            figures = newFigures(existing);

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

        function upperCellsShowCorrelationAndMismatch(tc)
            % Each cell above the diagonal must print the sample correlation of its
            % two errors and, in parentheses, that minus the predicted correlation.
            stream = RandStream('mt19937ar', 'Seed', 1);
            mixing = eye(18) + 0.5 * randn(stream, 18);
            endpoint.reference_state = zeros(18, 1);
            endpoint.reference_state([4, 14]) = 1;
            endpoint.covariance = mixing * mixing';
            endpoint.errors = randn(stream, 40, 18);
            endpoint.label = 'only';
            monte_carlo.endpoints = endpoint;
            monte_carlo.run_count = 40;
            config.length_scale = 2;
            config.time_scale = 4;
            options.corner_ellipse_sigma = 3;
            options.plot_modes.relative_corner = "show";
            relative = tetherFilterSupport.relativeStateDistribution(endpoint, config);
            sample = corrcoef(relative.errors);
            sigma = sqrt(diag(relative.covariance));
            predicted = relative.covariance ./ (sigma * sigma');
            upper = triu(true(6), 1);
            expected = compose("%.2f (%+.2f)", sample(upper), ...
                               sample(upper) - predicted(upper));
            existing = watchFigures(tc);

            tetherFilterSupport.plots.plotRelativeCorner(monte_carlo, config, options);
            fig = newFigures(existing);

            % Only the upper cells hold text of two lines.
            shown = get(findall(fig, 'Type', 'text'), 'String');
            shown = shown(cellfun(@(lines) iscell(lines) && numel(lines) == 2, shown));
            shown = cellfun(@(lines) strjoin(string(lines), " "), shown);
            shown = shown(endsWith(shown, ")") & startsWith(shown, ["-", "0", "1"]));
            tc.verifyEqual(sort(shown), sort(expected));
        end

    end
end

function shown_title = residualTitle(tc, monte_carlo, config, options)
    % The layout title of plotMeasurementHistory's post-fit figure, by line.
    existing = watchFigures(tc);
    tetherFilterSupport.plots.plotMeasurementHistory(monte_carlo, config, options, ...
                                                     'residual', ...
                                                     'residual_covariance', ...
                                                     "Post-fit residuals");
    layout = findall(newFigures(existing), 'Type', 'tiledlayout');
    shown_title = string(layout.Title.String);
end
