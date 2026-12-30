% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        LunarApogeesTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.lunarApogees (experiments/gnss_l1): every
    % interior maximum of a known distance curve, found to the hour.

    methods (Test)

        function findsEachMaximumToTheHour(tc)
            % A distance with its peaks 27.55 days apart, the first at 10 days.
            DAY_S = 86400;
            PERIOD_S = 27.55 * DAY_S;
            FIRST_PEAK_S = 10 * DAY_S;
            MEAN_KM = 385000;
            SWING_KM = 21000;
            phase = @(et) 2 * pi * (et - FIRST_PEAK_S) / PERIOD_S;
            distance_km = @(et) MEAN_KM + SWING_KM * cos(phase(et));
            query = @(et) [distance_km(et); 0; 0];
            apogees = gnssL1Support.lunarApogees(query, [0, 90 * DAY_S]);
            expected_s = FIRST_PEAK_S + (0:2) * PERIOD_S;
            tc.verifyEqual(apogees.epochs_et, expected_s, 'AbsTol', 1800);
            tc.verifyEqual(apogees.distance_km, (MEAN_KM + SWING_KM) * [1, 1, 1], ...
                           'AbsTol', 1);
        end

        function leavesOutTheWindowEdges(tc)
            % A distance still rising at the end has no apogee there.
            apogees = gnssL1Support.lunarApogees(@(et) [et; 0; 0], [0, 86400]);
            tc.verifyEmpty(apogees.epochs_et);
        end

    end
end
