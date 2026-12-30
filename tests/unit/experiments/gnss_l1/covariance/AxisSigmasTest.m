% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        AxisSigmasTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.covariance.axisSigmas (experiments/gnss_l1):
    % square roots of the diagonal, off-diagonal entries ignored, NaN kept.

    methods (Test)

        function readsTheDiagonalOfEachSample(tc)
            % Two samples, the second with off-diagonal entries that must
            % not leak into the sigmas.
            covariance_m2 = cat(3, diag([4, 9, 16]), [25, 3, 1; 3, 36, 2; 1, 2, 49]);
            tc.verifyEqual(gnssL1Support.covariance.axisSigmas(covariance_m2), ...
                           [2, 5; 3, 6; 4, 7]);
        end

        function noFixStaysNaN(tc)
            sigma_m = gnssL1Support.covariance.axisSigmas(nan(3, 3));
            tc.verifyTrue(all(isnan(sigma_m)));
        end

    end
end
