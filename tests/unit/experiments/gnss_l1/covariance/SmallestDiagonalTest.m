% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        SmallestDiagonalTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.covariance.smallestDiagonal
    % (experiments/gnss_l1): two made-up sets whose least-volume covering
    % diagonal is known by hand, and the coverage it promises.

    properties (Constant)
        % fminsearch stops when steps in log shape fall under 1e-8; the
        % order statistic makes the minimum a corner, so allow 1e-4.
        relative_tolerance = 1e-4
    end

    methods (Test)

        function scaledCopiesNeedTheNinthLargest(tc)
            % P_t = t D for t = 1..10: covering 90% means covering 9 D,
            % and no diagonal smaller in volume does, so R = 9 D.
            shape_m2 = diag([2e8, 4e4, 3e4]);
            samples = shape_m2 .* reshape(1:10, 1, 1, []);
            bound = gnssL1Support.covariance.smallestDiagonal(samples, 0.9);
            tc.verifyEqual(bound.covariance_m2, 9 * shape_m2, ...
                           'RelTol', tc.relative_tolerance);
            tc.verifyEqual(bound.covered_fraction, 0.9);
        end

        function twoNeedlesNeedBothLongAxes(tc)
            % Half the samples long in x, half long in y: covering all of
            % them needs diag(100, 100, 1). The median start is
            % diag(50.5, 50.5, 1), so the search must change the shape.
            samples = cat(3, repmat(diag([100, 1, 1]), 1, 1, 4), ...
                          repmat(diag([1, 100, 1]), 1, 1, 4));
            bound = gnssL1Support.covariance.smallestDiagonal(samples, 1);
            tc.verifyEqual(diag(bound.covariance_m2), [100; 100; 1], ...
                           'RelTol', tc.relative_tolerance);
            tc.verifyEqual(bound.sigma_m, [10; 10; 1], ...
                           'RelTol', tc.relative_tolerance);
            tc.verifyEqual(bound.covered_fraction, 1);
        end

        function tiltedSamplesAreCoveredAtLeastAsAsked(tc)
            % Twenty needles tilted 0 to 5.7 deg with lengths growing: the
            % bound covers at least 75% of them, and is diagonal.
            tilts_deg = linspace(0, 5.7, 20);
            lengths_m = linspace(10e3, 40e3, 20);
            samples = zeros(3, 3, 20);
            for k = 1:20
                turn = [cosd(tilts_deg(k)), -sind(tilts_deg(k)), 0; ...
                        sind(tilts_deg(k)), cosd(tilts_deg(k)), 0; 0, 0, 1];
                samples(:, :, k) = turn * diag([lengths_m(k), 200, 150].^2) * turn.';
            end
            bound = gnssL1Support.covariance.smallestDiagonal(samples, 0.75);
            covered = gnssL1Support.covariance.covers(bound.covariance_m2, samples);
            tc.verifyGreaterThanOrEqual(mean(covered), 0.75);
            tc.verifyEqual(bound.covered_fraction, mean(covered));
            tc.verifyEqual(bound.covariance_m2, diag(diag(bound.covariance_m2)));
        end

    end
end
