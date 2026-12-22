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

        function frameCheckGatesOnlyWhenEnforced(tc)
            % An inertial arc that drifts from the pulsating one fails validation by
            % default; with enforce_frame_check off the same error is reported
            % and the run passes, but a continuity defect still fails it.
            [parameters, options, patches] = haloInputs.padded(tc);
            tc.verifyTrue(options.enforce_frame_check);
            % The equilibrium is at rest in the pulsating frame, so a loose
            % integration tolerance spoils only the inertial arc.
            options.validation_ode = odeset('RelTol', 1e-3, 'AbsTol', 1e-3);
            validate = @ephemerisHaloSupport.validateResult;

            result = haloInputs.convergedResult(patches);
            gated = validate(result, parameters, options);
            tc.assertGreaterThan(gated.max_frame_error, options.validation_tolerance);
            tc.verifyFalse(gated.passed);

            options.enforce_frame_check = false;
            reported = validate(result, parameters, options);
            tc.verifyTrue(reported.passed);
            tc.verifyEqual(reported.max_frame_error, gated.max_frame_error);

            broken = haloInputs.convergedResult(patches);
            broken.patches.states(1, 2) = broken.patches.states(1, 2) + 1e-4;
            tc.verifyFalse(validate(broken, parameters, options).passed);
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
