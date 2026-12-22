% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        UnitConversionsTest < matlab.unittest.TestCase
    % Tests for the unit factors coa.util.metersPerKilometer, secondsPerMinute,
    % secondsPerHour and secondsPerDay (no derivation equation).

    methods (Test)

        function factorsHaveTheirDefinedValues(tc)
            % Each factor must be exactly its defined count, written out here as
            % the oracle, so a mistyped factor cannot reach every conversion.
            tc.verifyEqual(coa.util.metersPerKilometer(), 1000);
            tc.verifyEqual(coa.util.secondsPerMinute(), 60);
            tc.verifyEqual(coa.util.secondsPerHour(), 3600);
            tc.verifyEqual(coa.util.secondsPerDay(), 86400);
        end

    end
end
