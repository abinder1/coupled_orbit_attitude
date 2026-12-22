% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        ValidateResultTest < matlab.unittest.TestCase
    % Tests for ephemerisHaloSupport.validateResult, the independent checks of
    % an epsilon-one solution (no derivation equation).
    methods (Test)

        function validateResultPassesOnCircularReference(tc)
            % An equilibrium reference passes every independent check.
            [parameters, options, patches] = haloInputs.padded(tc);
            validate = @ephemerisHaloSupport.validateResult;
            result = haloInputs.convergedResult(patches);
            validation = validate(result, parameters, options);
            tc.verifyTrue(validation.passed);
            tc.verifyLessThan(validation.max_segment_error, 1e-9);
            tc.verifyLessThan(validation.max_frame_error, 1e-9);
            tc.verifySize(validation.segment_state_defect, [6, 8]);
            tc.verifySize(validation.segment_position_m, [1, 8]);
            tc.verifyLessThan(validation.ballistic_position_km, 1e-9);
            tc.verifyLessThan(validation.ballistic_velocity_ms, 1e-6);
        end

        function validateResultFlagsBrokenPatch(tc)
            % A displaced patch fails validation with the expected position defect.
            [parameters, options, patches] = haloInputs.padded(tc);
            result = haloInputs.convergedResult(patches);
            result.patches.states(1, 2) = result.patches.states(1, 2) + 1e-4;
            validate = @ephemerisHaloSupport.validateResult;
            validation = validate(result, parameters, options);
            tc.verifyFalse(validation.passed);
            tc.verifyGreaterThan(validation.max_segment_error, ...
                                 options.validation_tolerance);
            tc.verifyEqual(validation.segment_position_m(1), 0.1, 'AbsTol', 1e-6);
            tc.verifyEqual(validation.segment_error(1), ...
                           norm(validation.segment_state_defect(:, 1), Inf));
        end

    end
end
