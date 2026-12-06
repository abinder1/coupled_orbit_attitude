% Copyright (c) 2026 Andrew Binder

classdef PulsatingFrameTransformsTest < matlab.unittest.TestCase
    methods (TestMethodSetup)

        function addToolboxPath(tc)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function stateAndAccelerationRoundTrip(tc)
            import coa.frame.*
            to_puls_accel = @rotatingToPulsatingAcceleration;
            to_rot_accel = @pulsatingToRotatingAcceleration;
            L = 1.4;
            L_dot = -0.07;
            L_ddot = 0.03;
            rotating = [0.8; -0.4; 0.2; 0.1; 0.3; -0.2];
            rotating_accel = [-0.5; 0.6; 0.15];
            pulsating = rotatingToPulsatingState(rotating, L, L_dot);
            pulsating_accel = to_puls_accel(rotating_accel, pulsating, L, L_dot, ...
                                            L_ddot);
            actual_state = pulsatingToRotatingState(pulsating, L, L_dot);
            actual_accel = to_rot_accel(pulsating_accel, pulsating, L, L_dot, L_ddot);

            tc.verifyEqual(actual_state, rotating, 'AbsTol', 1e-14);
            tc.verifyEqual(actual_accel, rotating_accel, 'AbsTol', 1e-14);
        end

        function mapsMatchIndependentTimeDerivatives(tc)
            import coa.frame.*
            to_puls_accel = @rotatingToPulsatingAcceleration;
            to_rot_accel = @pulsatingToRotatingAcceleration;
            step = 1e-3;
            for time = [-0.4, 0, 0.7]
                [pulsating, pulsating_accel, L, L_dot, L_ddot] = trajectory(time);
                rotating = pulsatingToRotatingState(pulsating, L, L_dot);
                rotating_accel = to_rot_accel(pulsating_accel, pulsating, L, L_dot, ...
                                              L_ddot);
                position_plus = rotatingPosition(time + step);
                position_minus = rotatingPosition(time - step);
                velocity_fd = (position_plus - position_minus) / (2 * step);
                accel_fd = (position_plus - 2 * rotatingPosition(time) + ...
                            position_minus) / step^2;
                rotating_fd = [rotatingPosition(time); velocity_fd];
                state_fd = rotatingToPulsatingState(rotating_fd, L, L_dot);
                pulsating_accel_fd = to_puls_accel(accel_fd, pulsating, L, L_dot, ...
                                                   L_ddot);

                tc.verifyEqual(rotating(1:3), rotatingPosition(time), 'AbsTol', 1e-14);
                tc.verifyEqual(rotating(4:6), velocity_fd, 'AbsTol', 1e-8);
                tc.verifyEqual(rotating_accel, accel_fd, 'AbsTol', 1e-8);
                tc.verifyEqual(state_fd, pulsating, 'AbsTol', 1e-8);
                tc.verifyEqual(pulsating_accel_fd, pulsating_accel, 'AbsTol', 1e-8);
            end
        end

        function threeBodyJacobianMatchesStateMap(tc)
            import coa.frame.*
            [~, ~, L, L_dot] = trajectory(0.7);
            state = sin(1:18)';
            rotating = pulsatingThreeBodyJacobian(L, L_dot) * state;
            for body = 1:3
                rows = coa.util.bodyRows(body);
                tc.verifyEqual(rotating(rows), ...
                               pulsatingToRotatingState(state(rows), L, L_dot), ...
                               'AbsTol', 1e-15);
            end
        end

        function fixedAndPhysicalUnitsAgree(tc)
            import coa.frame.*
            to_puls_accel = @rotatingToPulsatingAcceleration;
            to_rot_accel = @pulsatingToRotatingAcceleration;
            [pulsating, pulsating_accel, L, L_dot, L_ddot] = trajectory(0.7);
            length_scale = 384400;
            time_scale = 375190;
            scaled_state = pulsatingToRotatingState(pulsating, L, L_dot);
            scaled_accel = to_rot_accel(pulsating_accel, pulsating, L, L_dot, L_ddot);
            L_phys = L * length_scale;
            L_dot_phys = L_dot * length_scale / time_scale;
            L_ddot_phys = L_ddot * length_scale / time_scale^2;
            pulsating_phys = [pulsating(1:3); pulsating(4:6) / time_scale];
            pulsating_accel_phys = pulsating_accel / time_scale^2;
            physical_state = pulsatingToRotatingState(pulsating_phys, L_phys, ...
                                                      L_dot_phys);
            physical_accel = to_rot_accel(pulsating_accel_phys, pulsating_phys, ...
                                          L_phys, L_dot_phys, L_ddot_phys);
            recovered_state = rotatingToPulsatingState(physical_state, L_phys, ...
                                                       L_dot_phys);
            recovered_accel = to_puls_accel(physical_accel, pulsating_phys, ...
                                            L_phys, L_dot_phys, L_ddot_phys);

            tc.verifyEqual(physical_state, ...
                           [length_scale * scaled_state(1:3); ...
                            length_scale / time_scale * scaled_state(4:6)], ...
                           'RelTol', 1e-14);
            tc.verifyEqual(physical_accel, ...
                           length_scale / time_scale^2 * scaled_accel, 'RelTol', 1e-14);
            tc.verifyEqual(recovered_state, pulsating_phys, 'RelTol', 1e-14);
            tc.verifyEqual(recovered_accel, pulsating_accel_phys, 'RelTol', 1e-13);
        end

        function rejectsInvalidScales(tc)
            import coa.frame.*
            to_puls_accel = @rotatingToPulsatingAcceleration;
            to_rot_accel = @pulsatingToRotatingAcceleration;
            tc.verifyError(@() rotatingToPulsatingState(zeros(6, 1), 0, 0), ...
                           'MATLAB:validators:mustBePositive');
            tc.verifyError(@() pulsatingToRotatingState(zeros(6, 1), -1, 0), ...
                           'MATLAB:validators:mustBePositive');
            tc.verifyError(@() to_puls_accel(zeros(3, 1), zeros(6, 1), 0, 0, 0), ...
                           'MATLAB:validators:mustBePositive');
            tc.verifyError(@() to_rot_accel(zeros(3, 1), zeros(6, 1), 0, 0, 0), ...
                           'MATLAB:validators:mustBePositive');
            tc.verifyError(@() pulsatingThreeBodyJacobian(0, 0), ...
                           'MATLAB:validators:mustBePositive');
        end

    end
end

function [pulsating, pulsating_accel, l, l_dot, l_ddot] = trajectory(time)
    l = 1.4 - 0.07 * time + 0.015 * time^2;
    l_dot = -0.07 + 0.03 * time;
    l_ddot = 0.03;
    rho = [0.8; -0.4; 0.2] + time * [0.1; 0.3; -0.2] + ...
          0.5 * time^2 * [-0.02; 0.04; 0.03];
    rho_dot = [0.1; 0.3; -0.2] + time * [-0.02; 0.04; 0.03];
    rho_accel = [-0.02; 0.04; 0.03];
    pulsating = [rho; rho_dot];
    pulsating_accel = rho_accel;
end

function position = rotatingPosition(time)
    L = 1.4 - 0.07 * time + 0.015 * time^2;
    rho = [0.8; -0.4; 0.2] + time * [0.1; 0.3; -0.2] + ...
          0.5 * time^2 * [-0.02; 0.04; 0.03];
    position = L * rho;
end
