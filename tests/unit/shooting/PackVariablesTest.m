% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PackVariablesTest < matlab.unittest.TestCase
    % Tests for coa.shooting.packVariables, unpackVariables and
    % coa.shooting.internal.variableLayout (eq:hh-variables, eq:hh-constraints).
    methods (Test)

        function roundTripPreservesLayout(tc)
            % Packing follows [states(:); durations; epochs(2:end)], and unpacking
            % restores the struct and keeps metadata.
            patches = struct('states', reshape(1:24, 6, 4), ...
                             'durations', [0.1, 0.2, 0.3], ...
                             'epochs', [2, 2.1, 2.3, 2.6], ...
                             'start_time', 2, 'kepler_times', [0, 0.1, 0.3, 0.6]);
            variables = coa.shooting.packVariables(patches);
            tc.verifySize(variables, [8 * 4 - 2, 1]);
            tc.verifyEqual(variables, [patches.states(:); patches.durations(:); ...
                                       patches.epochs(2:end).']);
            tc.verifyEqual(coa.shooting.unpackVariables(variables, patches), patches);
            variables(end) = 2.7;
            actual = coa.shooting.unpackVariables(variables, patches);
            tc.verifyEqual(actual.epochs, [2, 2.1, 2.3, 2.7]);
            tc.verifyEqual(actual.kepler_times, patches.kepler_times);
        end

        function rejectsBadSizesAndFixedEpoch(tc)
            % A short vector and a first epoch that differs from start_time raise
            % errors.
            patches = struct('states', zeros(6, 2), 'durations', 0.1, ...
                             'epochs', [1, 1.1], 'start_time', 1);
            variables = coa.shooting.packVariables(patches);
            tc.verifyError(@() coa.shooting.unpackVariables(variables(1:end - 1), ...
                                                            patches), ...
                           'coa:shooting:unpackVariables:InvalidSize');
            patches.start_time = 2;
            tc.verifyError(@() coa.shooting.packVariables(patches), ...
                           'coa:shooting:packVariables:InconsistentStartTime');
        end

        function threePatchLayoutIsHandWorked(tc)
            % Three patches: states in columns 1-18, durations 19-20, free epochs
            % 21-22; segment 1 defects in rows 1-6 and 7, segment 2 in 8-13 and 14.
            layout = coa.shooting.internal.variableLayout(3);

            tc.verifyEqual(layout.states, reshape(1:18, 6, 3));
            tc.verifyEqual(layout.durations, [19, 20]);
            tc.verifyEqual(layout.epochs, [NaN, 21, 22]);
            tc.verifyEqual(layout.variable_count, 22);
            tc.verifyEqual(layout.state_defects, [1:6; 8:13]');
            tc.verifyEqual(layout.epoch_defects, [7, 14]);
            tc.verifyEqual(layout.constraint_count, 14);
        end

        function columnsPickEachPackedQuantity(tc)
            % Indexing a packVariables vector with the layout's columns must give
            % back the states, durations and free epochs of four patches.
            patches = struct('states', reshape(1:24, 6, 4) / 10, ...
                             'durations', [0.1, 0.2, 0.3], ...
                             'epochs', [2, 2.1, 2.3, 2.6], 'start_time', 2);
            variables = coa.shooting.packVariables(patches);
            layout = coa.shooting.internal.variableLayout(4);

            tc.verifyEqual(variables(layout.states), patches.states);
            tc.verifyEqual(variables(layout.durations)', patches.durations);
            tc.verifyEqual(variables(layout.epochs(2:end))', patches.epochs(2:end));
            tc.verifyEqual(layout.variable_count, numel(variables));
        end

        function rejectsFewerThanTwoPatches(tc)
            % One patch has no segment, so no layout.
            tc.verifyError(@() coa.shooting.internal.variableLayout(1), ...
                           'MATLAB:validators:mustBeGreaterThan');
        end

    end
end
