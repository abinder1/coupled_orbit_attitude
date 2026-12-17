% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PerturbInitialStateTest < matlab.unittest.TestCase
    % Tests for coa.sim.perturbInitialState: its draw comes from the stream passed in

    methods (Test)

        function sampleIsStateplusFactorTimesStreamDraw(tc)
            % The sample is x + A * randn(stream, 18, 1): replaying the seed gives
            % the same draw, and the result matches that formula exactly.
            initial_state = (1:18)';
            initial_factor = diag(0.1 * (1:18));
            seed = 4;

            stream = RandStream("mt19937ar", "Seed", seed);
            sample = coa.sim.perturbInitialState(stream, initial_state, initial_factor);
            replay = RandStream("mt19937ar", "Seed", seed);
            expected = initial_state + initial_factor * randn(replay, 18, 1);

            tc.verifyEqual(sample, expected);
        end

        function globalStreamIsUntouched(tc)
            % Drawing from a passed stream leaves the global stream's state as it was.
            global_before = rng;

            coa.sim.perturbInitialState(RandStream("mt19937ar", "Seed", 9), ...
                                        zeros(18, 1), eye(18));

            tc.verifyEqual(rng, global_before);
        end

    end
end
