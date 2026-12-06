% Copyright (c) 2026 Andrew Binder

classdef StateRowsTest < matlab.unittest.TestCase
    % Tests for coa.util.positionRows, velocityRows and bodyRows.
    methods (Test)

        function returnsAllRowsWithoutBody(tc)
            tc.verifyEqual(coa.util.positionRows(), 1:9);
            tc.verifyEqual(coa.util.velocityRows(), 10:18);
        end

        function returnsOneBodysRows(tc)
            tc.verifyEqual(coa.util.positionRows(2), 4:6);
            tc.verifyEqual(coa.util.velocityRows(3), 16:18);
            tc.verifyEqual(coa.util.bodyRows(1), [1:3, 10:12]);
        end

        function bodiesPartitionTheState(tc)
            rows = [coa.util.bodyRows(1), coa.util.bodyRows(2), coa.util.bodyRows(3)];
            tc.verifyEqual(sort(rows), 1:18);
        end

        function rejectsUnknownBody(tc)
            tc.verifyError(@() coa.util.positionRows(4), ?MException);
            tc.verifyError(@() coa.util.bodyRows(0), ?MException);
        end

    end
end
