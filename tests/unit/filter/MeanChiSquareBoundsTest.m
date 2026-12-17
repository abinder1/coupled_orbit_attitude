% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        MeanChiSquareBoundsTest < matlab.unittest.TestCase
    % Tests for coa.filter.meanChiSquareBounds (eq:pf-anees-bounds)

    methods (Test)

        function matchesClosedFormForTwoTotalDegreesOfFreedom(tc)
            % Two runs of one dof: the mean of chi-square(2) / 2 has quantiles
            % -log(1 - p), so the 90% bounds are -log(0.95) and -log(0.05).
            [lower, upper] = coa.filter.meanChiSquareBounds(2, 1, 0.9);

            tc.verifyEqual(lower, -log(0.95), "AbsTol", 1e-14);
            tc.verifyEqual(upper, -log(0.05), "AbsTol", 1e-14);
        end

        function preservesDegreesOfFreedomShape(tc)
            % A 2x2 dof matrix gives 2x2 bounds that bracket each dof and equal
            % the scalar call for each element.
            dof = [1, 2; 6, 18];
            [lower, upper] = coa.filter.meanChiSquareBounds(100, dof, 0.95);

            tc.verifySize(lower, size(dof));
            tc.verifySize(upper, size(dof));
            tc.verifyLessThan(lower, dof);
            tc.verifyGreaterThan(upper, dof);

            for k = 1:numel(dof)
                [scalar_lower, scalar_upper] = ...
                    coa.filter.meanChiSquareBounds(100, dof(k), 0.95);
                tc.verifyEqual(lower(k), scalar_lower);
                tc.verifyEqual(upper(k), scalar_upper);
            end
        end

        function invalidInputsAreRejected(tc)
            % Run counts of 0, 1.5 or Inf, empty, zero, negative, fractional or NaN dof,
            % and confidences of 0, 1, -0.1 or NaN must all error.
            for count = {0, 1.5, Inf}
                calculate = @() coa.filter.meanChiSquareBounds(count{1}, 2, 0.95);

                tc.verifyError(calculate, ?MException);
            end

            for dof = {[], 0, [1, -2], 1.5, NaN}
                tc.verifyError(@() coa.filter.meanChiSquareBounds(1, dof{1}, 0.95), ...
                               ?MException);
            end

            for confidence = {0, 1, -0.1, NaN}
                calculate = @() coa.filter.meanChiSquareBounds(1, 2, confidence{1});

                tc.verifyError(calculate, ?MException);
            end
        end

    end
end
