% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        LinearReferenceTest < matlab.unittest.TestCase
    % Tests for coa.tether.linearReference (eq:pf-reference-length)

    methods (Test)

        function lengthGrowsLinearlyWithConstantRate(tc)
            % Hand-computed: from length 2 at rate 0.5, the length at time 3 is
            % 2 + 0.5 * 3 = 3.5; the rate and gains pass through and the acceleration
            % is zero.
            reference = coa.tether.linearReference(3, 2, 0.5, 4, 0.25);

            expected = struct('length', 3.5, 'rate', 0.5, 'acceleration', 0, ...
                              'stiffness', 4, 'damping', 0.25);
            tc.verifyEqual(reference, expected);
        end

        function startsAtTheInitialLength(tc)
            % At time 0 the reference is the initial length and rate, also for a
            % shrinking tether (negative rate).
            reference = coa.tether.linearReference(0, 1.5, -0.2, 0, 0);

            tc.verifyEqual(reference.length, 1.5);
            tc.verifyEqual(reference.rate, -0.2);
        end

    end
end
