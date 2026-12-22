% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        EmbInertialStatesTest < matlab.unittest.TestCase
    % Tests for coa.frame.embInertialStates
    methods (Test)

        function invertsEmframeAtEachEpoch(tc)
            % Converting back with emframe's inverse at each column's own
            % epoch recovers every pulsating state.
            parameters = testInputs.circularEphemerisInputs();
            times = [0, 0.4, 1.3];
            pulsating = [0.8, 0.9, 1.1; 0, 0.1, -0.2; 0.1, 0, 0.05; ...
                         0, 0.02, 0.01; 0.3, 0.2, -0.1; 0, 0.01, 0];

            inertial = coa.frame.embInertialStates(times, pulsating, parameters);

            to_pulsating = @emframe.orbit.embInertialToPulsating;
            for k = 1:numel(times)
                moon = parameters.ephemeris.moon(times(k));
                recovered = to_pulsating(inertial(:, k), moon);
                tc.verifyEqual(recovered, pulsating(:, k), 'AbsTol', 1e-12);
            end
        end

        function rejectsMismatchedCounts(tc)
            % Fewer times than states would leave zero columns.
            parameters = testInputs.circularEphemerisInputs();
            states = repmat([0.8; 0; 0.1; 0; 0.3; 0], 1, 3);
            for times = {0, [0, 1, 2, 3]}
                convert = @() coa.frame.embInertialStates(times{1}, states, ...
                                                          parameters);
                tc.verifyError(convert, 'coa:frame:embInertialStates:SampleCount');
            end
        end

    end
end
