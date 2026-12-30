% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        DailyQuantilesTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.figures.year.dailyQuantiles (experiments/gnss_l1):
    % each day summarized on its own, NaN samples left out, empty days NaN.

    methods (Test)

        function eachDayGetsItsOwnQuantiles(tc)
            % Day 1 holds 1, 2, 3 and day 2 holds 10, 20, 30, interleaved
            % in time: min, median and max come back day by day.
            values = [1, 10, 2, 20, 3, 30];
            day_of_year = [1, 2, 1, 2, 1, 2];
            band = gnssL1Support.figures.year.dailyQuantiles(values, day_of_year, ...
                                                             [0, 0.5, 1]);
            tc.verifyEqual(band, [1, 10; 2, 20; 3, 30]);
        end

        function nanSamplesAreLeftOut(tc)
            % A NaN (no fix) does not turn the day's median into NaN.
            values = [4, NaN, 8];
            band = gnssL1Support.figures.year.dailyQuantiles(values, [1, 1, 1], 0.5);
            tc.verifyEqual(band, 6);
        end

        function dayWithNoValueIsNan(tc)
            % Day 2 has only NaN and day 3 has no sample at all: both stay
            % NaN, so a band drawn from them leaves a gap.
            values = [5, NaN, 7];
            on_day = [1, 2, 4];
            band = gnssL1Support.figures.year.dailyQuantiles(values, on_day, [0, 1]);
            tc.verifyEqual(band, [5, NaN, NaN, 7; 5, NaN, NaN, 7]);
        end

    end
end
