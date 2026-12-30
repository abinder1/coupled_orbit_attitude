% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        DecadeLimitsTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.figures.year.decadeLimits (experiments/gnss_l1):
    % whole decades around the data, headroom on top, NaN left out.

    methods (Test)

        function roundsOutToWholeDecades(tc)
            % 30 m to 2e5 m spans the decades 10 m to 1e6 m.
            limits = gnssL1Support.figures.year.decadeLimits([30, 4e3, 2e5], 0);
            tc.verifyEqual(limits, [10, 1e6], 'RelTol', 1e-12);
        end

        function addsHeadroomOnTop(tc)
            % One decade of headroom lifts only the top limit.
            limits = gnssL1Support.figures.year.decadeLimits([30, 2e5], 1);
            tc.verifyEqual(limits, [10, 1e7], 'RelTol', 1e-12);
        end

        function leavesOutNan(tc)
            % A day with no value does not reach the limits.
            limits = gnssL1Support.figures.year.decadeLimits([NaN, 50, 500], 0);
            tc.verifyEqual(limits, [10, 1e3], 'RelTol', 1e-12);
        end

    end
end
