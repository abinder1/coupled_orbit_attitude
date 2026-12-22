% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        RunMonteCarloTest < matlab.unittest.TestCase
    % Tests for coa.sim.runMonteCarlo's array shapes
    % (eq:pf-anees); FilterRunTest covers its errors.
    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function singleUpdateKeepsOneAneesRowPerUpdate(tc)
            % With one update, ANEES stays [updates x blocks], so the report
            % reads block b from column b.
            [config, parameters, scenario, initial] = testInputs.twoUpdateScenario();
            config.measurement_times = 0.001;

            result = runTwoTrials(config, parameters, scenario, initial);

            tc.verifyEqual(result.anees, reshape(mean(result.nees, 1), 1, []));
        end

    end
end

function result = runTwoTrials(config, parameters, scenario, initial)
    % A two-run Monte Carlo after its reference filter run, from one seed.
    stream = RandStream("mt19937ar", "Seed", 1);
    filter_run = coa.sim.runFilter(stream, scenario, initial.state, ...
                                   initial.covariance, config, parameters, ...
                                   'samples_per_interval', 3);
    result = coa.sim.runMonteCarlo(stream, scenario, initial, filter_run, config, ...
                                   parameters, 'run_count', 2);
end
