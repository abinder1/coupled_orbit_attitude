% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PerturbInitialStateTest < matlab.unittest.TestCase
    % Tests for coa.sim.perturbInitialState: its draw comes from the stream passed in

    properties (Constant)
        % Any draw must pass; the seeds are fixed only so a failure repeats.
        sample_seed = 4
        global_check_seed = 9
    end

    methods (Test)

        function sampleIsStateplusFactorTimesStreamDraw(tc)
            % The sample is x + A * randn(stream, 18, 1): replaying the seed gives
            % the same draw, and the result matches that formula exactly.
            initial_state = (1:18)';
            initial_factor = diag(0.1 * (1:18));

            stream = RandStream("mt19937ar", "Seed", tc.sample_seed);
            sample = coa.sim.perturbInitialState(stream, initial_state, initial_factor);
            replay = RandStream("mt19937ar", "Seed", tc.sample_seed);
            expected = initial_state + initial_factor * randn(replay, 18, 1);

            tc.verifyEqual(sample, expected);
        end

        function globalStreamIsUntouched(tc)
            % Drawing from a passed stream leaves the global stream's state as it was.
            global_before = rng;

            stream = RandStream("mt19937ar", "Seed", tc.global_check_seed);
            coa.sim.perturbInitialState(stream, zeros(18, 1), eye(18));

            tc.verifyEqual(rng, global_before);
        end

    end
end
