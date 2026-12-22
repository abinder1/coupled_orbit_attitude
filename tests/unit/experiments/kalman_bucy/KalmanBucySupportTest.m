% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        KalmanBucySupportTest < matlab.unittest.TestCase
    % Tests for kalmanBucySupport: runDifferences, the scenario it feeds,
    % runMonteCarlo's checkpoint, and the GPS cases' sigma metrics.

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

        function timeToStayBelowIgnoresBriefDips(tc)
            % 8 dips under 10 at t = 1, rises, and is under 10 for good at t = 3;
            % the last value, 4, is never under 3; all of it is under 100.
            times = kalmanBucySupport.timeToStayBelow(0:4, [50, 8, 20, 10, 4], ...
                                                      [100, 10, 5, 3]);
            tc.verifyEqual(times, [0, 3, 4, NaN]);

            % A NaN sigma is not below any limit.
            tc.verifyEqual(kalmanBucySupport.timeToStayBelow(0:2, [1, NaN, 1], 5), 2);
        end

        function gpsMetricsListEveryBodyAndAxis(tc)
            % One case whose sigmas halve from 80 m to 40 m, so body 3 ends at
            % twice its 20 m analytic limit and passes 50 m at the last sample.
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            options = struct('output_folder', folder.Folder, 'duration_s', 10);
            results.case_info = struct('label', "Case A", 'sigma_m', [3, 2, 2]);
            results.cases.steady_sigma_m = [20, 20, 20];
            results.cases.analysis = struct('time_s', [0, 10], ...
                                            'position_sigma_m', ...
                                            repmat([80, 40], 9, 1), ...
                                            'position_error_m', ...
                                            [zeros(9, 1), (1:9)']);

            file = kalmanBucySupport.reports.writeGpsMetrics(results, options);

            rows = splitlines(string(fileread(file)));
            rows = rows(contains(rows, regexpPattern("^[123] [xyz]")));
            tc.verifyNumElements(rows, 9);
            columns = split(strip(regexprep(rows(9), "\s+", " ")))';
            tc.verifyEqual(columns, ["3", "z", "40", "9", "2.000", "|", "0", ...
                                     "0", "0", "0", "10", "NaN", "NaN", "NaN"]);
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

        function resumedMonteCarloMatchesUninterruptedOne(tc)
            % Stop a 3-run, 2-case Monte Carlo in its second run, resume it, and
            % compare with one that never stopped.
            [scenarios, options] = shortMonteCarlo();
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file = fullfile(folder.Folder, "checkpoint.mat");
            rng(options.seed, 'twister');
            expected = kalmanBucySupport.runMonteCarlo(scenarios, options);

            % The truth's noise factor is asked for once per run plus once per
            % rate evaluation, so a limit just past the first run's count stops
            % the second run partway.
            calls = containers.Map({'count'}, {0});
            counted = scenarios;
            counted(1).noise_factor = @(x) countedFactor(scenarios(1), x, calls, Inf);
            one_run = options;
            one_run.monte_carlo_runs = 1;
            rng(options.seed, 'twister');
            kalmanBucySupport.runMonteCarlo(counted, one_run);
            limit = calls('count') + 5;
            calls('count') = 0;
            counted(1).noise_factor = @(x) countedFactor(scenarios(1), x, calls, limit);
            rng(options.seed, 'twister');
            tc.verifyError(@() kalmanBucySupport.runMonteCarlo(counted, options, ...
                                                               "run", file), ...
                           'test:Stopped');
            tc.verifyEqual(load(file).finished, 1);

            rng(options.seed, 'twister');
            resumed = kalmanBucySupport.runMonteCarlo(scenarios, options, "run", file);
            tc.verifyEqual(rmfield(resumed, 'seconds'), rmfield(expected, 'seconds'));
            tc.verifyTrue(all(isfinite([resumed.seconds]), 'all'));
        end

        function checkpointOfAnotherSetupIsRefused(tc)
            % A checkpoint must not be continued from another rng state.
            [scenarios, options] = shortMonteCarlo();
            options.monte_carlo_runs = 1;
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file = fullfile(folder.Folder, "checkpoint.mat");
            run = @() kalmanBucySupport.runMonteCarlo(scenarios, options, "run", file);
            rng(options.seed, 'twister');
            run();
            rng(options.seed + 1, 'twister');
            tc.verifyError(run, 'kalmanBucySupport:runMonteCarlo:CheckpointMismatch');
        end

    end
end

function [scenarios, options] = shortMonteCarlo()
    % Three 5 s runs of two noise cases.
    options = kalmanBucySupport.demoOptions();
    options.duration_s = 5;
    options.monte_carlo_runs = 3;
    scenarios = kalmanBucySupport.makeScenario(options);
    options.noise_sigma_m = [30, 20, 20];
    scenarios(2) = kalmanBucySupport.makeScenario(options);
end

function [density, factor] = countedFactor(scenario, x, calls, limit)
    % The scenario's noise factor, until it has been asked for limit times.
    calls('count') = calls('count') + 1;
    if calls('count') > limit
        error('test:Stopped', 'Stopped partway through a run.');
    end
    [density, factor] = scenario.noise_factor(x);
end
