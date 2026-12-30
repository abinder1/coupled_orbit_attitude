% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        CoversTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.covariance.covers and largestRatio
    % (experiments/gnss_l1): a bound covers itself and anything smaller,
    % not a sample that pokes out along one direction, and the test does
    % not depend on the axes; the ratio is the least scale that covers.

    properties (Constant)
        % A needle like the L1 fixes: 15 km along x, 200 m and 150 m across.
        needle_m2 = diag([15000, 200, 150].^2)
    end

    methods (Test)

        function boundCoversItselfAndSmaller(tc)
            % R covers R (on its surface) and 0.9 R (strictly inside).
            samples = cat(3, tc.needle_m2, 0.9 * tc.needle_m2);
            tc.verifyEqual(gnssL1Support.covariance.covers(tc.needle_m2, samples), ...
                           [true, true]);
        end

        function sampleLongerAcrossIsNotCovered(tc)
            % One percent more variance along y alone pokes out of R.
            sample = tc.needle_m2;
            sample(2, 2) = 1.01 * sample(2, 2);
            tc.verifyFalse(gnssL1Support.covariance.covers(tc.needle_m2, sample));
        end

        function smallTiltPokesOutOfTheNeedle(tc)
            % The same needle tilted 1 deg about z is not inside R: its long
            % axis swings 15000 sin(1 deg) = 262 m across, past the 200 m
            % of R. Diagonal entries alone would miss this. A bound 10%
            % longer along x and 700 m across holds it (worked numerically:
            % 659 m is the least across size at 16.5 km along).
            turn = [cosd(1), -sind(1), 0; sind(1), cosd(1), 0; 0, 0, 1];
            tilted = turn * tc.needle_m2 * turn.';
            tc.verifyFalse(gnssL1Support.covariance.covers(tc.needle_m2, tilted));
            roomier_m2 = diag([16500, 700, 150].^2);
            tc.verifyTrue(gnssL1Support.covariance.covers(roomier_m2, tilted));
        end

        function ratioIsTheLeastCoveringScale(tc)
            % diag(2, 4, 9) needs twice diag(1, 4, 9) along x; the needle
            % tilted 1 deg needs 1.5127 times diag(15000, 400, 150)^2
            % (numpy.linalg.eigvalsh on the same matrices, 1.51267381).
            ratio = gnssL1Support.covariance.largestRatio(diag([1, 4, 9]), ...
                                                          diag([2, 4, 9]));
            tc.verifyEqual(ratio, 2, 'RelTol', 1e-12);
            turn = [cosd(1), -sind(1), 0; sind(1), cosd(1), 0; 0, 0, 1];
            tilted = turn * tc.needle_m2 * turn.';
            shape_m2 = diag([15000, 400, 150].^2);
            ratio = gnssL1Support.covariance.largestRatio(shape_m2, tilted);
            tc.verifyEqual(ratio, 1.51267381, 'RelTol', 1e-8);
        end

        function rotatingBoundAndSampleTogetherChangesNothing(tc)
            % Containment is a property of the two ellipsoids, not of the axes.
            sample = diag([14000, 150, 140].^2);
            turn = [1, 0, 0; 0, cosd(30), -sind(30); 0, sind(30), cosd(30)] * ...
                   [cosd(20), 0, sind(20); 0, 1, 0; -sind(20), 0, cosd(20)];
            turned_bound_m2 = turn * tc.needle_m2 * turn.';
            turned_sample_m2 = turn * sample * turn.';
            is_covered = gnssL1Support.covariance.covers(turned_bound_m2, ...
                                                         turned_sample_m2);
            tc.verifyTrue(is_covered);
        end

    end
end
