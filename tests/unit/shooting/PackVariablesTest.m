% Copyright (c) 2026 Andrew Binder

classdef PackVariablesTest < matlab.unittest.TestCase
    % Tests eq:hh-variables.
    methods (TestMethodSetup)

        function addToolboxPath(tc)
            % Put the toolbox on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            tc.addTeardown(@path, original_path);
        end

    end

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

    end
end
