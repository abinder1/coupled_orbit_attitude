% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        WithSeparatorsTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.figures.withSeparators (experiments/gnss_l1):
    % commas between thousands, none in short numbers, rounding, sign.

    methods (Test)

        function groupsThousands(tc)
            % Every group of three digits from the right gets a comma.
            tc.verifyEqual(gnssL1Support.figures.withSeparators(334410), "334,410");
            tc.verifyEqual(gnssL1Support.figures.withSeparators(1234567), "1,234,567");
        end

        function leavesShortNumbersAlone(tc)
            % Three digits or fewer need no comma.
            tc.verifyEqual(gnssL1Support.figures.withSeparators(463), "463");
            tc.verifyEqual(gnssL1Support.figures.withSeparators(0), "0");
        end

        function roundsAndKeepsTheSign(tc)
            % A fraction rounds first; a minus sign stays in front.
            tc.verifyEqual(gnssL1Support.figures.withSeparators(36863.6), "36,864");
            tc.verifyEqual(gnssL1Support.figures.withSeparators(-50000), "-50,000");
        end

    end
end
