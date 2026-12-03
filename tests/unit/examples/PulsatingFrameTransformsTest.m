% Copyright (c) 2026 Andrew Binder

classdef PulsatingFrameTransformsTest < matlab.unittest.TestCase
    methods (TestMethodSetup)

        function addExamplePath(tc)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'examples'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function stateAndAccelerationRoundTrip(tc)
            import tetherFilterDemoSupport.*
            to_puls_accel = @rotatingToPulsatingAcceleration;
            to_rot_accel = @pulsatingToRotatingAcceleration;
            L = 1.4;
            L_dot = -0.07;
            L_ddot = 0.03;
            n = 0.8;
            n_dot = 0.06;
            rotating = [0.8; -0.4; 0.2; 0.1; 0.3; -0.2];
            rotating_accel = [-0.5; 0.6; 0.15];
            pulsating = rotatingToPulsatingState(rotating, L, L_dot, n);
            pulsating_accel = to_puls_accel(rotating_accel, pulsating, L, L_dot, ...
                                            L_ddot, n, n_dot);
            actual_state = pulsatingToRotatingState(pulsating, L, L_dot, n);
            actual_accel = to_rot_accel(pulsating_accel, pulsating, L, L_dot, ...
                                        L_ddot, n, n_dot);

            tc.verifyEqual(actual_state, rotating, 'AbsTol', 1e-14);
            tc.verifyEqual(actual_accel, rotating_accel, 'AbsTol', 1e-14);
        end

        function mapsMatchIndependentTimeDerivatives(tc)
            import tetherFilterDemoSupport.*
            to_puls_accel = @rotatingToPulsatingAcceleration;
            to_rot_accel = @pulsatingToRotatingAcceleration;
            step = 1e-3;
            for time = [-0.4, 0, 0.7]
                [pulsating, pulsating_accel, L, L_dot, L_ddot, n, n_dot] = ...
                    trajectory(time);
                rotating = pulsatingToRotatingState(pulsating, L, L_dot, n);
                rotating_accel = to_rot_accel(pulsating_accel, pulsating, L, L_dot, ...
                                              L_ddot, n, n_dot);
                position_plus = rotatingPosition(time + step);
                position_minus = rotatingPosition(time - step);
                velocity_fd = (position_plus - position_minus) / (2 * step);
                accel_fd = (position_plus - 2 * rotatingPosition(time) + ...
                            position_minus) / step^2;
                rotating_fd = [rotatingPosition(time); velocity_fd];
                state_fd = rotatingToPulsatingState(rotating_fd, L, L_dot, n);
                pulsating_accel_fd = to_puls_accel(accel_fd, pulsating, L, L_dot, ...
                                                   L_ddot, n, n_dot);

                tc.verifyEqual(rotating(1:3), rotatingPosition(time), 'AbsTol', 1e-14);
                tc.verifyEqual(rotating(4:6), velocity_fd, 'AbsTol', 1e-8);
                tc.verifyEqual(rotating_accel, accel_fd, 'AbsTol', 1e-8);
                tc.verifyEqual(state_fd, pulsating, 'AbsTol', 1e-8);
                tc.verifyEqual(pulsating_accel_fd, pulsating_accel, 'AbsTol', 1e-8);
            end
        end

        function fixedAndPhysicalUnitsAgree(tc)
            import tetherFilterDemoSupport.*
            to_puls_accel = @rotatingToPulsatingAcceleration;
            to_rot_accel = @pulsatingToRotatingAcceleration;
            [pulsating, pulsating_accel, L, L_dot, L_ddot, n, n_dot] = trajectory(0.7);
            length_scale = 384400;
            time_scale = 375190;
            scaled_state = pulsatingToRotatingState(pulsating, L, L_dot, n);
            scaled_accel = to_rot_accel(pulsating_accel, pulsating, L, L_dot, ...
                                        L_ddot, n, n_dot);
            L_phys = L * length_scale;
            L_dot_phys = L_dot * length_scale / time_scale;
            L_ddot_phys = L_ddot * length_scale / time_scale^2;
            n_phys = n / time_scale;
            n_dot_phys = n_dot / time_scale^2;
            physical_state = pulsatingToRotatingState(pulsating, L_phys, ...
                                                      L_dot_phys, n_phys);
            physical_accel = to_rot_accel(pulsating_accel, pulsating, ...
                                          L_phys, L_dot_phys, L_ddot_phys, ...
                                          n_phys, n_dot_phys);
            recovered_state = rotatingToPulsatingState(physical_state, L_phys, ...
                                                       L_dot_phys, n_phys);
            recovered_accel = to_puls_accel(physical_accel, pulsating, ...
                                            L_phys, L_dot_phys, L_ddot_phys, ...
                                            n_phys, n_dot_phys);

            tc.verifyEqual(physical_state, ...
                           [length_scale * scaled_state(1:3); ...
                            length_scale / time_scale * scaled_state(4:6)], ...
                           'RelTol', 1e-14);
            tc.verifyEqual(physical_accel, ...
                           length_scale / time_scale^2 * scaled_accel, 'RelTol', 1e-14);
            tc.verifyEqual(recovered_state, pulsating, 'AbsTol', 1e-14);
            tc.verifyEqual(recovered_accel, pulsating_accel, 'AbsTol', 1e-14);
        end

        function rejectsInvalidScales(tc)
            import tetherFilterDemoSupport.*
            to_puls_accel = @rotatingToPulsatingAcceleration;
            to_rot_accel = @pulsatingToRotatingAcceleration;
            tc.verifyError(@() rotatingToPulsatingState(zeros(6, 1), 0, 0, 1), ...
                           'MATLAB:validators:mustBePositive');
            tc.verifyError(@() pulsatingToRotatingState(zeros(6, 1), 1, 0, 0), ...
                           'MATLAB:validators:mustBePositive');
            tc.verifyError(@() to_puls_accel(zeros(3, 1), zeros(6, 1), ...
                                             1, 0, 0, 0, 0), ...
                           'MATLAB:validators:mustBePositive');
            tc.verifyError(@() to_rot_accel(zeros(3, 1), zeros(6, 1), ...
                                            0, 0, 0, 1, 0), ...
                           'MATLAB:validators:mustBePositive');
        end

    end
end

function [pulsating, pulsating_accel, l, l_dot, l_ddot, n, n_dot] = trajectory(time)
    l = 1.4 - 0.07 * time + 0.015 * time^2;
    l_dot = -0.07 + 0.03 * time;
    l_ddot = 0.03;
    n = sqrt(1.3 / l^3);
    n_dot = -1.5 * n * l_dot / l;
    rho = [0.8; -0.4; 0.2] + time * [0.1; 0.3; -0.2] + ...
          0.5 * time^2 * [-0.02; 0.04; 0.03];
    rho_dot = [0.1; 0.3; -0.2] + time * [-0.02; 0.04; 0.03];
    rho_accel = [-0.02; 0.04; 0.03];
    u = rho_dot / n;
    pulsating = [rho; u];
    pulsating_accel = (rho_accel - n_dot * u) / n^2;
end

function position = rotatingPosition(time)
    L = 1.4 - 0.07 * time + 0.015 * time^2;
    rho = [0.8; -0.4; 0.2] + time * [0.1; 0.3; -0.2] + ...
          0.5 * time^2 * [-0.02; 0.04; 0.03];
    position = L * rho;
end
