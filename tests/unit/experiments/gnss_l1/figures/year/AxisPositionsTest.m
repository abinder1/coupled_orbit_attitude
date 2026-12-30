% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        AxisPositionsTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.figures.year.axisPositions (experiments/
    % gnss_l1): each month centered on its whole number, and days counted
    % from 1 at the start of the year.

    methods (Test)

        function placesDatesOnBothAxes(tc)
            % 1 Jan 00:00, noon on 15 Feb and 1 Dec 00:00 of 2027.
            J2000 = datetime(2000, 1, 1, 12, 0, 0);
            times = datetime(2027, [1, 2, 12], [1, 15, 1], [0, 12, 0], 0, 0);
            epochs_et = seconds(times - J2000);
            positions = gnssL1Support.figures.year.axisPositions(epochs_et);
            expected_month = [0.5, 1.5 + 14.5 / 28, 11.5];
            tc.verifyEqual(positions.month, expected_month, 'AbsTol', 1e-9);
            tc.verifyEqual(positions.day, [1, 46.5, 335], 'AbsTol', 1e-9);
        end

    end
end
