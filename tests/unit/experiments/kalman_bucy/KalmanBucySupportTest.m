% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        KalmanBucySupportTest < matlab.unittest.TestCase
    % Tests for kalmanBucySupport: runDifferences, and the scenario it feeds.

    methods (Test)

        function runDifferencesMatchesHandWorkedNumbers(tc)
            % Reference P = 4 I, so every reference sigma is 2. The run is off by
            % 6 in one component at the first output and by [3; 4] at the last,
            % and its last P is 4 I with one entry raised to 8.
            reference.states = zeros(18, 2);
            reference.covariances = repmat(4 * eye(18), 1, 1, 2);
            states = reference.states;
            states(2, 1) = 6;
            states([1, 9], 2) = [3; 4];
            states(10, 2) = 100;  % velocity: not part of a position difference
            covariances = reference.covariances;
            covariances(5, 5, 2) = 8;

            d = kalmanBucySupport.runDifferences(states, covariances, reference, 10);

            tc.verifyEqual(d.position_sigma, 3, 'AbsTol', 1e-14);
            tc.verifyEqual(d.final_m, 50, 'AbsTol', 1e-12);
            tc.verifyEqual(d.covariance, 4 / (4 * sqrt(18)), 'RelTol', 1e-14);
            tc.verifyEqual(d.min_eigenvalue, 0.5, 'RelTol', 1e-14);
        end

        function shortScenarioRunsThroughTheFilter(tc)
            % A 5 s run from the demo's options: the payload meets the catch
            % mechanism at the end, and the filter pulls the 100 km prior in.
            options = kalmanBucySupport.demoOptions();
            options.duration_s = 5;
            rng(options.seed, 'twister');
            scenario = kalmanBucySupport.makeScenario(options);
            estimate = scenario.truth_state + scenario.initial_factor * randn(18, 1);
            truth = kalmanBucySupport.simulateTruth(scenario, estimate, ...
                                                    scenario.duration);
            solver_options = odeset('MaxStep', scenario.record_step);
            run_filter = @coa.filter.kalmanBucy.runFilter;
            [states, covariances] = ...
                run_filter(truth.grid, estimate, scenario.initial_covariance, ...
                           truth.record, scenario.dynamics, ...
                           scenario.measurement_model, scenario.switch_rate, ...
                           'transient_options', solver_options, ...
                           'steady_options', solver_options, ...
                           'breakpoints', truth.grid);
            tc.verifySize(states, [18, numel(truth.grid)]);
            tc.verifyTrue(all(isfinite(states), 'all'));

            % Position sigmas end far below the 100 km prior, near
            % sqrt(R / t) = 10 m * sqrt(10 s / 5 s), about 14 m per axis.
            meters = scenario.length_km * coa.util.metersPerKilometer();
            sigma_m = sqrt(diag(covariances(1:9, 1:9, end))) * meters;
            tc.verifyLessThan(sigma_m, 50);
            tc.verifyGreaterThan(min(eig(covariances(:, :, end))), 0);
        end

    end
end
