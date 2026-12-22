% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        AlignedAxesTest < matlab.unittest.TestCase
    % Tests for coa.tether.alignedAxes.

    methods (Test)

        function coordinateAxesMatchExpectedDirection(tc)
            % Row 1 lies along the position and row 3 along position x velocity: on the
            % x axis with velocity toward +y the frame is the identity; toward -y, y and
            % z flip.
            tc.verifyEqual(coa.tether.alignedAxes([2; 0; 0], [1; 3; 0]), eye(3));
            tc.verifyEqual(coa.tether.alignedAxes([2; 0; 0], [1; -3; 0]), ...
                           diag([1, -1, -1]));
        end

        function obliqueFrameIsRightHandedAndOrthonormal(tc)
            % For a general position and velocity, row 1 is the unit position, row 3
            % the unit normal position x velocity, and the matrix is orthonormal with
            % det +1.
            position = [1; 2; 2];
            velocity = [-2; 1; 0.5];
            frame = coa.tether.alignedAxes(position, velocity);
            normal = cross(position, velocity);

            tc.verifyEqual(frame(1, :)', position / norm(position), "AbsTol", 1e-15);
            tc.verifyEqual(frame(3, :)', normal / norm(normal), "AbsTol", 1e-15);
            tc.verifyEqual(frame * frame', eye(3), "AbsTol", 1e-14);
            tc.verifyEqual(det(frame), 1, "AbsTol", 1e-14);
        end

        function nearParallelVectorsAreNotRejected(tc)
            % A velocity 1e-14 off the position direction is still independent, so no
            % tolerance rejects it and the frame is the identity.
            frame = coa.tether.alignedAxes([1; 0; 0], [1; 1e-14; 0]);

            tc.verifyEqual(frame, eye(3));
        end

        function singularAndInvalidInputsAreRejected(tc)
            % A zero position, a velocity parallel to it or a zero velocity raises the
            % Singular error id; a NaN position fails mustBeFinite.
            tc.verifyError(@() coa.tether.alignedAxes(zeros(3, 1), [1; 0; 0]), ...
                           'coa:tether:alignedAxes:Singular');
            tc.verifyError(@() coa.tether.alignedAxes([1; 2; 3], [2; 4; 6]), ...
                           'coa:tether:alignedAxes:Singular');
            tc.verifyError(@() coa.tether.alignedAxes([1; 0; 0], zeros(3, 1)), ...
                           'coa:tether:alignedAxes:Singular');
            tc.verifyError(@() coa.tether.alignedAxes([1; NaN; 0], [0; 1; 0]), ...
                           'MATLAB:validators:mustBeFinite');
        end

    end
end
