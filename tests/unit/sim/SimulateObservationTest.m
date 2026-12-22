% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        SimulateObservationTest < matlab.unittest.TestCase
    % Tests for coa.sim.internal.estimate.simulateObservation
    % (eq:pf-simulated-measurement)

    properties (Constant)
        % Any fixed seed: the test replays the same stream for its reference.
        seed = 3
        % L * L' rebuilds R from its Cholesky factor in a few roundings each of
        % entries up to 4, so it agrees with R to a small multiple of eps(4).
        factor_roundoff = 10 * eps(4)
    end

    methods (Test)

        function addsCorrelatedNoiseFromTheStream(tc)
            % A linear model h = H x with a correlated 2x2 R: the observation must
            % be H x + chol(R, 'lower') * randn, the draws taken from the given
            % stream, and noise_chol * noise_chol' must give R back.
            H = [1, 2, 0; 0, -1, 3];
            R = [4, 1; 1, 2];
            model = @(x) deal(H * x, H, R);
            truth = [0.5; -1; 2];
            stream = RandStream("mt19937ar", "Seed", tc.seed);

            [observation, noise_chol] = ...
                coa.sim.internal.estimate.simulateObservation(stream, model, truth);
            reference = RandStream("mt19937ar", "Seed", tc.seed);
            expected = H * truth + chol(R, 'lower') * randn(reference, 2, 1);

            % The same arithmetic on the same draws, so the match is exact.
            tc.verifyEqual(observation, expected);
            tc.verifyEqual(noise_chol * noise_chol', R, 'AbsTol', tc.factor_roundoff);
            tc.verifyTrue(istril(noise_chol));
        end

    end
end
