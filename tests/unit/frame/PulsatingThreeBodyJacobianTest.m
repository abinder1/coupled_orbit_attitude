% Copyright (c) 2026 Andrew Binder

classdef PulsatingThreeBodyJacobianTest < matlab.unittest.TestCase
    % Tests for coa.frame.pulsatingThreeBodyJacobian (the per-body maps are tested in
    % emframe's PulsatingMapsTest) (eq:pf-three-body-jacobian)
    methods (TestMethodSetup)

        function addToolboxPath(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function matchesTheStateMapForEachBody(tc)
            % Check that it matches the state map for each body.
            [~, ~, L, L_dot] = trajectory(0.7);
            state = sin(1:18)';
            rotating = coa.frame.pulsatingThreeBodyJacobian(L, L_dot) * state;

            for body = 1:3
                rows = coa.util.bodyRows(body);
                expected = emframe.orbit.pulsatingToRotating(state(rows), L, L_dot);

                tc.verifyEqual(rotating(rows), expected, 'AbsTol', 1e-15);
            end
        end

        function rejectsNonpositiveSeparation(tc)
            % Check that it rejects nonpositive separation.
            tc.verifyError(@() coa.frame.pulsatingThreeBodyJacobian(0, 0), ...
                           'MATLAB:validators:mustBePositive');
        end

    end
end

function [pulsating, pulsating_accel, l, l_dot, l_ddot] = trajectory(time)
    % Quadratic pulsating state and separation histories with exact derivatives.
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
