% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        LeastChangeWeightsTest < matlab.unittest.TestCase
    % Tests for coa.shooting.leastChangeWeights (eq:hh-cost)

    methods (Test)

        function weightsEachPackedVariable(tc)
            % One sparse diagonal weight per packed variable: states, then
            % durations, then free epochs.
            patches = struct('states', zeros(6, 3), 'durations', [1, 1], ...
                             'epochs', [0, 1, 2], 'start_time', 0);
            variable_count = numel(coa.shooting.packVariables(patches));

            weights = coa.shooting.leastChangeWeights(3);

            tc.verifyTrue(issparse(weights));
            tc.verifySize(weights, [variable_count, variable_count]);
            tc.verifyEqual(full(diag(weights)), ...
                           [ones(18, 1); zeros(2, 1); 1e-3 * ones(2, 1)]);
            tc.verifyEqual(nnz(weights - diag(diag(weights))), 0);
        end

    end
end
