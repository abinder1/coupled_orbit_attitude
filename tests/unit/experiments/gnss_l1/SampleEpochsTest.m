% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        SampleEpochsTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.sampleEpochs (experiments/gnss_l1): the
    % sample count of a whole number of steps, with and without a
    % floating-point hair off, and the error for a part step.

    properties (Constant)
        step_s = 300
        % April 2027 at 5 min steps: 30 days of 288 samples.
        april_samples = 30 * 288
        % 2027-04-01 00:00 UTC in ET, about 8.55e8 s past J2000.
        april_start_et = 8.548848691839e8
        % A duration this far off a whole number of steps still counts as
        % whole: rounding size, far below the millionth-of-a-step limit.
        rounding_s = 1e-7
    end

    methods (Test)

        function wholeDayGivesOneSampleAStep(tc)
            % 86400 s at 300 s: samples at 0, 300, ..., 86100 s.
            epochs = gnssL1Support.sampleEpochs(0, 86400, tc.step_s);
            tc.verifyEqual(epochs, (0:287) * tc.step_s);
        end

        function hairShortKeepsTheLastSample(tc)
            % A month a rounding hair short still gets all its samples.
            duration_s = tc.april_samples * tc.step_s - tc.rounding_s;
            epochs = gnssL1Support.sampleEpochs(tc.april_start_et, duration_s, ...
                                                tc.step_s);
            tc.verifyNumElements(epochs, tc.april_samples);
            tc.verifyEqual(epochs(end) - epochs(1), ...
                           (tc.april_samples - 1) * tc.step_s);
        end

        function partStepIsAnError(tc)
            % 550 s at 300 s steps: neither one sample nor two is meant.
            tc.verifyError(@() gnssL1Support.sampleEpochs(0, 550, tc.step_s), ...
                           'gnssL1:sampleEpochs:NotWholeSteps');
        end

    end
end
