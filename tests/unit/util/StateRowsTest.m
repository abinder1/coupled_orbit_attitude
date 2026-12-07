% Copyright (c) 2026 Andrew Binder

classdef StateRowsTest < matlab.unittest.TestCase
    % Tests for coa.util.positionRows, velocityRows, bodyRows, splitState and
    % joinState.
    methods (Test)

        function returnsAllRowsWithoutBody(tc)
            % Check that it returns all rows without body.
            tc.verifyEqual(coa.util.positionRows(), 1:9);
            tc.verifyEqual(coa.util.velocityRows(), 10:18);
        end

        function returnsOneBodysRows(tc)
            % Check that it returns one body's rows.
            tc.verifyEqual(coa.util.positionRows(2), 4:6);
            tc.verifyEqual(coa.util.velocityRows(3), 16:18);
            tc.verifyEqual(coa.util.bodyRows(1), [1:3, 10:12]);
        end

        function bodiesPartitionTheState(tc)
            % Check that bodies partition the state.
            rows = [coa.util.bodyRows(1), coa.util.bodyRows(2), coa.util.bodyRows(3)];

            tc.verifyEqual(sort(rows), 1:18);
        end

        function rejectsUnknownBody(tc)
            % Check that it rejects unknown body.
            tc.verifyError(@() coa.util.positionRows(4), ?MException);
            tc.verifyError(@() coa.util.bodyRows(0), ?MException);
        end

        function splitAndJoinAreInverses(tc)
            % Check that split and join are inverses.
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
            % Check that it rejects malformed states.
            tc.verifyError(@() coa.util.splitState(1:7), ...
                           'coa:util:splitState:InvalidLength');
            tc.verifyError(@() coa.util.splitState(zeros(0, 1)), ...
                           'coa:util:splitState:InvalidLength');
            tc.verifyError(@() coa.util.joinState(zeros(3, 2), zeros(3, 1)), ...
                           'coa:util:joinState:BodyCountMismatch');
        end

    end
end
