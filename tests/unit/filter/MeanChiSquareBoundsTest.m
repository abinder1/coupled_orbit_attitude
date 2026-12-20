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
            % and confidences of 0, 1, -0.1 or NaN must each fail the validator named
            % beside them (transposed, since a for loop steps through columns).
            bad_counts = {
                          0, 'mustBePositive'
                          1.5, 'mustBeInteger'
                          Inf, 'mustBeFinite'}';
            for bad_count = bad_counts
                [count, validator] = bad_count{:};
                calculate = @() coa.filter.meanChiSquareBounds(count, 2, 0.95);

                tc.verifyError(calculate, ['MATLAB:validators:', validator]);
            end

            bad_dofs = {
                        [], 'mustBeNonempty'
                        0, 'mustBePositive'
                        [1, -2], 'mustBePositive'
                        1.5, 'mustBeInteger'
                        NaN, 'mustBeFinite'}';
            for bad_dof = bad_dofs
                [dof, validator] = bad_dof{:};
                calculate = @() coa.filter.meanChiSquareBounds(1, dof, 0.95);

                tc.verifyError(calculate, ['MATLAB:validators:', validator]);
            end

            bad_confidences = {
                               0, 'mustBeGreaterThan'
                               1, 'mustBeLessThan'
                               -0.1, 'mustBeGreaterThan'
                               NaN, 'mustBeFinite'}';
            for bad_confidence = bad_confidences
                [confidence, validator] = bad_confidence{:};
                calculate = @() coa.filter.meanChiSquareBounds(1, 2, confidence);

                tc.verifyError(calculate, ['MATLAB:validators:', validator]);
            end
        end

    end
end
