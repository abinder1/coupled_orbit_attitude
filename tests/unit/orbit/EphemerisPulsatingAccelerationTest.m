% Copyright (c) 2026 Andrew Binder

classdef EphemerisPulsatingAccelerationTest < matlab.unittest.TestCase
    % Tests for coa.orbit.ephemerisPulsatingAcceleration
    % (eq:pf-rotating-ephemeris-acceleration) and
    % coa.orbit.ephemerisPulsatingJacobian (eq:hh-ephemeris-jacobian)
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            addpath(fullfile(root, 'tests', 'support'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function pulsatingAccelerationMatchesRotatingDerivative(tc)
            % Check that pulsating acceleration matches rotating derivative.
            import coa.frame.pulsatingFrameScales
            import coa.orbit.ephemerisPulsatingAcceleration

            [parameters, ~, ~] = syntheticEphemerisInputs();
            force = parameters.force;
            total_gm = force.earth_gm + force.moon_gm;
            pulsating = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            to_rotating = @emframe.orbit.pulsatingToRotating;
            to_pulsating_accel = @emframe.orbit.rotatingToPulsatingAcceleration;
            fixture = refinementPointwiseInputs();
            physical_force = emframe.makeForceModel(fixture.constants, ...
                                                    [10, 399, 301], true);
            unit_scales = struct('length', 1, 'time', 1);
            physical_parameters = emframe.prepareScaledDynamics(fixture.ephemeris, ...
                                                                [0, 172800], ...
                                                                physical_force, ...
                                                                unit_scales);

            for time = [0, 0.12, 0.3]
                relative = parameters.ephemeris.moon(time);
                [length, length_rate, length_accel] = ...
                    pulsatingFrameScales(relative(:, 1:3), total_gm);
                rotating = to_rotating(pulsating, length, length_rate);
                derivative = emframe.dynamics.embRotating(time, rotating, parameters);
                expected = to_pulsating_accel(derivative(4:6), pulsating, length, ...
                                              length_rate, length_accel);
                actual = ephemerisPulsatingAcceleration(time, pulsating, parameters);
                time_scale = parameters.force.scales.time;
                physical_state = [pulsating(1:3); pulsating(4:6) / time_scale];
                physical = ephemerisPulsatingAcceleration(time * time_scale, ...
                                                          physical_state, ...
                                                          physical_parameters);

                tc.verifyGreaterThan(abs(length_rate), 1e-8);
                tc.verifyEqual(actual, expected, 'RelTol', 1e-12, 'AbsTol', 1e-12);
                tc.verifyEqual(physical * time_scale^2, actual, ...
                               'RelTol', 1e-12, 'AbsTol', 1e-12);
            end
        end

        function circularEphemerisAccelerationMatchesPulsatingCr3bp(tc)
            % A circular two-body Moon makes the Kepler rate constant, so the
            % truth is the CR3BP in Kepler-scaled time.
            import coa.orbit.ephemerisPulsatingAcceleration

            [parameters, mu] = circularEphemerisInputs();
            states = [0.6, 0.8; 0.1, -0.2; 0.12, 0.05; ...
                      0.02, -0.03; 0.24, 0.1; 0.01, -0.04];
            for time = [0, 0.12, 0.3]
                for k = 1:size(states, 2)
                    actual = ephemerisPulsatingAcceleration(time, states(:, k), ...
                                                            parameters);
                    expected = coa.orbit.pulsatingCr3bp(states(:, k), mu, 1, 0);

                    tc.verifyEqual(actual, expected, ...
                                   'RelTol', 1e-12, 'AbsTol', 1e-12);
                end
            end
        end

        function circularEphemerisJacobianMatchesPulsatingCr3bp(tc)
            % On the circular fixture the ephemeris Jacobian equals the analytic CR3BP
            % partials.
            import coa.orbit.ephemerisPulsatingJacobian
            import coa.orbit.pulsatingCr3bp

            [parameters, mu] = circularEphemerisInputs();
            states = [0.6, 0.8; 0.1, -0.2; 0.12, 0.05; ...
                      0.02, -0.03; 0.24, 0.1; 0.01, -0.04];
            for time = [0, 0.12, 0.3]
                for k = 1:size(states, 2)
                    [actual_rho, actual_v] = ...
                        ephemerisPulsatingJacobian(time, states(:, k), parameters);
                    [~, expected_rho, expected_v] = ...
                        pulsatingCr3bp(states(:, k), mu, 1, 0);

                    tc.verifyEqual(actual_rho, expected_rho, ...
                                   'RelTol', 1e-8, 'AbsTol', 1e-8);
                    tc.verifyEqual(actual_v, expected_v, ...
                                   'RelTol', 1e-8, 'AbsTol', 1e-8);
                end
            end
        end

        function syntheticEphemerisJacobianMatchesFourthOrderStencil(tc)
            % On the synthetic fixture the central-difference Jacobian matches a fourth-
            % order stencil.
            import coa.orbit.ephemerisPulsatingAcceleration
            import coa.orbit.ephemerisPulsatingJacobian

            [parameters, ~, ~] = syntheticEphemerisInputs();
            time = 0.12;
            pulsating = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            [da_drho, da_dv] = ...
                ephemerisPulsatingJacobian(time, pulsating, parameters);
            expected = zeros(3, 6);
            evaluate_acceleration = @ephemerisPulsatingAcceleration;
            for column = 1:6
                step = 1e-4 * max(1, abs(pulsating(column)));
                perturbation = zeros(6, 1);
                perturbation(column) = step;
                x = pulsating - 2 * perturbation;
                a_mm = evaluate_acceleration(time, x, parameters);
                x = pulsating - perturbation;
                a_m = evaluate_acceleration(time, x, parameters);
                x = pulsating + perturbation;
                a_p = evaluate_acceleration(time, x, parameters);
                x = pulsating + 2 * perturbation;
                a_pp = evaluate_acceleration(time, x, parameters);
                expected(:, column) = ...
                    (a_mm - 8 * a_m + 8 * a_p - a_pp) / (12 * step);
            end

            relative_error = norm([da_drho, da_dv] - expected, 'fro') / ...
                             max(1, norm(expected, 'fro'));
            tc.verifyLessThan(relative_error, 1e-7);
        end

    end
end
