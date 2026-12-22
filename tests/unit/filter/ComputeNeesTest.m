% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        ComputeNeesTest < matlab.unittest.TestCase
    % Tests for coa.filter.computeNees (eq:pf-nees, eq:pf-anees)

    methods (Test)

        function usesEachRunAndUpdatesCovariance(tc)
            % Two runs, two updates, three blocks, with run 2's covariance differing by
            % update: hand-worked e' * (P \ e) values catch any covariance mix-up.
            errors = zeros(2, 2, 2);
            errors(:, :, 1) = [2, 4; 2, 4];
            errors(:, :, 2) = [3, 6; 3, 6];
            covariances = zeros(2, 2, 2, 2);
            covariances(:, :, 1, 1) = diag([4, 9]);
            covariances(:, :, 2, 1) = diag([4, 9]);
            covariances(:, :, 1, 2) = diag([1, 9]);
            covariances(:, :, 2, 2) = diag([16, 36]);
            blocks = struct('rows', {1:2, 1, 2});

            actual = coa.filter.computeNees(errors, covariances, blocks);

            tc.verifySize(actual, [2, 2, 3]);
            tc.verifyEqual(actual(:, :, 1), [2, 8; 5, 2], "AbsTol", 1e-14);
            tc.verifyEqual(actual(:, :, 2), [1, 4; 4, 1], "AbsTol", 1e-14);
            tc.verifyEqual(actual(:, :, 3), [1, 4; 1, 1], "AbsTol", 1e-14);
        end

        function handlesSingletonDimensionsAndCorrelations(tc)
            % One run, one update, correlated P = [4, 1; 1, 9] and e = [2; 3] give
            % 60/35 by hand, unchanged by reordering rows; a scalar call gives 2^2 / 4.
            errors = reshape([2, 3], [1, 1, 2]);
            covariance = [4, 1; 1, 9];
            blocks = struct('rows', {[1, 2], [2, 1], 2});
            actual = coa.filter.computeNees(errors, covariance, blocks);

            tc.verifyEqual(reshape(actual, 1, []), [60 / 35, 60 / 35, 1], ...
                           "AbsTol", 1e-14);
            tc.verifyEqual(coa.filter.computeNees(2, 4, struct('rows', 1)), 1);
        end

        function rejectsCovarianceThatIsNotPositiveDefinite(tc)
            % An indefinite covariance, as roundoff leaves without process noise,
            % would give a negative NEES; a singular one would give Inf. A block
            % that avoids the bad states still works.
            errors = reshape([1, -1, 2], [1, 1, 3]);
            id = 'coa:filter:computeNees:NotPositiveDefinite';
            for corner = [1 + 1e-10, 1]
                covariance = [1, corner, 0; corner, 1, 0; 0, 0, 4];
                tc.verifyError(@() coa.filter.computeNees(errors, covariance, ...
                                                          struct('rows', 1:3)), id);
                tc.verifyEqual(coa.filter.computeNees(errors, covariance, ...
                                                      struct('rows', 3)), 1);
            end
        end

        function invalidShapesAndBlocksAreRejected(tc)
            % 4-D or empty errors, a mismatched covariance and blocks missing rows or
            % holding bad indices each raise their own computeNees error id.
            errors = zeros(2, 3, 4);
            covariance = repmat(eye(4), [1, 1, 3, 2]);
            valid = struct('rows', 1:4);

            for bad_errors = {zeros(2, 3, 4, 2), zeros(0, 3, 4), zeros(2, 0, 4)}
                calculate = @() coa.filter.computeNees(bad_errors{1}, covariance, ...
                                                       valid);

                tc.verifyError(calculate, 'coa:filter:computeNees:InvalidErrors');
            end
            tc.verifyError(@() coa.filter.computeNees(errors, eye(4), valid), ...
                           'coa:filter:computeNees:SizeMismatch');
            tc.verifyError(@() coa.filter.computeNees(errors, covariance, struct()), ...
                           'coa:filter:computeNees:InvalidBlocks');
            for rows = {[], 0, 5, 1.5, NaN, [1, 2; 3, 4]}
                block = struct('rows', rows{1});
                calculate = @() coa.filter.computeNees(errors, covariance, block);

                tc.verifyError(calculate, ...
                               'coa:filter:computeNees:InvalidBlocks');
            end
        end

    end
end
