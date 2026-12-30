% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        StoredCn0Test < matlab.unittest.TestCase
    % Tests for gnssL1Support.storedCn0 (experiments/gnss_l1): rounding to
    % hundredths, the NaN sentinel, and the read-back its help gives.

    properties (Constant)
        % Half a hundredth: the largest rounding error [dB-Hz].
        rounding_dbhz = 0.005
    end

    methods (Test)

        function roundsToHundredths(tc)
            stored = gnssL1Support.storedCn0([45.678, 23, -1.234]);
            tc.verifyEqual(stored, int16([4568, 2300, -123]));
        end

        function nanBecomesTheSentinel(tc)
            stored = gnssL1Support.storedCn0([NaN, 30; 31, NaN]);
            sentinel = intmin('int16');
            tc.verifyEqual(stored, int16([sentinel, 3000; 3100, sentinel]));
        end

        function readBackRecoversTheValue(tc)
            % The two lines of storedCn0's help, applied to its output.
            cn0_dbhz = [12.3456, NaN, 47.0049];
            stored = gnssL1Support.storedCn0(cn0_dbhz);
            back_dbhz = double(stored) / 100;
            back_dbhz(stored == intmin('int16')) = NaN;
            tc.verifyEqual(back_dbhz, cn0_dbhz, 'AbsTol', tc.rounding_dbhz);
            tc.verifyTrue(isnan(back_dbhz(2)));
        end

    end
end
