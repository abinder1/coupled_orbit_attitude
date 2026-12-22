% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        StateRowsTest < matlab.unittest.TestCase
    % Tests for coa.util.positionRows, velocityRows, bodyRows, splitState,
    % joinState and stateLength.
    methods (Test)

        function returnsAllRowsWithoutBody(tc)
            % With no body given, positionRows and velocityRows must return all nine
            % position rows 1:9 and all nine velocity rows 10:18.
            tc.verifyEqual(coa.util.positionRows(), 1:9);
            tc.verifyEqual(coa.util.velocityRows(), 10:18);
        end

        function returnsOneBodysRows(tc)
            % Hand-worked rows for one body: positions of body 2 are 4:6, velocities
            % of body 3 are 16:18, and body 1 is [1:3, 10:12].
            tc.verifyEqual(coa.util.positionRows(2), 4:6);
            tc.verifyEqual(coa.util.velocityRows(3), 16:18);
            tc.verifyEqual(coa.util.bodyRows(1), [1:3, 10:12]);
        end

        function bodiesPartitionTheState(tc)
            % The three bodies' rows, sorted, must be exactly 1:18: no gaps or overlaps,
            % and stateLength must count all 18.
            rows = [coa.util.bodyRows(1), coa.util.bodyRows(2), coa.util.bodyRows(3)];

            tc.verifyEqual(sort(rows), 1:18);
            tc.verifyEqual(coa.util.stateLength(), 18);
        end

        function rejectsUnknownBody(tc)
            % Body numbers outside 1 to 3 (4 and 0) must raise an error.
            tc.verifyError(@() coa.util.positionRows(4), ...
                           'MATLAB:validators:mustBeMember');
            tc.verifyError(@() coa.util.bodyRows(0), 'MATLAB:validators:mustBeMember');
        end

        function splitAndJoinAreInverses(tc)
            % For 1 to 3 bodies, splitState puts each body in its own column and
            % joinState rebuilds the input; with 3 bodies the columns must match
            % positionRows and velocityRows.
            for state = {(1:6)', (1:12)', (1:18)'}
                [positions, velocities] = coa.util.splitState(state{1});
                count = numel(state{1}) / 6;

                tc.verifyEqual(positions(:, end), (3 * count - 2:3 * count)');
                tc.verifyEqual(velocities(:, 1), (3 * count + 1:3 * count + 3)');
                tc.verifyEqual(coa.util.joinState(positions, velocities), state{1});
            end

            [positions, velocities] = coa.util.splitState((1:18)');

            tc.verifyEqual(positions(:, 2), (coa.util.positionRows(2))');
            tc.verifyEqual(velocities(:, 3), (coa.util.velocityRows(3))');
        end

        function rejectsMalformedStates(tc)
            % A length that is not a positive multiple of 6 must raise InvalidLength;
            % position and velocity arrays with different body counts must raise
            % BodyCountMismatch.
            tc.verifyError(@() coa.util.splitState(1:7), ...
                           'coa:util:splitState:InvalidLength');
            tc.verifyError(@() coa.util.splitState(zeros(0, 1)), ...
                           'coa:util:splitState:InvalidLength');
            tc.verifyError(@() coa.util.joinState(zeros(3, 2), zeros(3, 1)), ...
                           'coa:util:joinState:BodyCountMismatch');
        end

    end
end
