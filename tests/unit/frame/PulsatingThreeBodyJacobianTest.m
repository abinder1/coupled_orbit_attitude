% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PulsatingThreeBodyJacobianTest < matlab.unittest.TestCase
    % Tests for coa.frame.pulsatingThreeBodyJacobian (the per-body maps are tested in
    % emframe's PulsatingMapsTest) (eq:pf-three-body-jacobian)
    methods (Test)

        function matchesTheStateMapForEachBody(tc)
            % The 18-state Jacobian times a state must equal emframe's per-body
            % pulsatingToRotating map applied to each body's rows.
            [L, L_dot] = separationHistory(0.7);
            state = sin(1:18)';
            rotating = coa.frame.pulsatingThreeBodyJacobian(L, L_dot) * state;

            for body = 1:3
                rows = coa.util.bodyRows(body);
                expected = emframe.orbit.pulsatingToRotating(state(rows), L, L_dot);

                tc.verifyEqual(rotating(rows), expected, 'AbsTol', 1e-15);
            end
        end

        function rejectsNonpositiveSeparation(tc)
            % A zero separation must fail the mustBePositive validator.
            tc.verifyError(@() coa.frame.pulsatingThreeBodyJacobian(0, 0), ...
                           'MATLAB:validators:mustBePositive');
        end

    end
end

function [l, l_dot] = separationHistory(time)
    % Quadratic Earth-Moon separation and its exact rate at time.
    l = 1.4 - 0.07 * time + 0.015 * time^2;
    l_dot = -0.07 + 0.03 * time;
end
