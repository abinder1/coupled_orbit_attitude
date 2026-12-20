% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) Cr3bpTest < matlab.unittest.TestCase
    % Tests for coa.orbit.cr3bp (eq:pf-cr3bp-geometry, eq:pf-cr3bp-acceleration,
    % eq:pf-cr3bp-components, eq:pf-cr3bp-jacobian)

    properties (TestParameter)
        mu = {coa.orbit.earthMoonMassRatio(), 0.3, 1e-6}
        state = {
                 [0.3; 0.2; 0.1; 0.01; -0.03; 0.04], ...
                 [-0.8; 0.5; -0.2; 0.1; 0.2; -0.3], ...
                 [1.1; -0.4; 0.0; 0.0; 0.0; 0.0]}
        wrong_size_state = {zeros(5, 1), zeros(7, 1), zeros(6, 2)}
        wrong_type_state = {struct("x", zeros(6, 1)), {zeros(6, 1)}}
        wrong_size_mu = {[0.1; 0.2], [0.1, 0.2], []}
        wrong_type_mu = {struct("mu", 0.1), {0.1}}
    end

    methods (Test)

        % (1) Input validation

        function rejectsStateOfWrongSize(tc, wrong_size_state)
            % States of length 5 or 7 and a 6x2 matrix must fail the size check.
            tc.verifyError(@() coa.orbit.cr3bp(wrong_size_state, 0.01), ...
                           'MATLAB:validation:IncompatibleSize');
        end

        function rejectsStateOfWrongType(tc, wrong_type_state)
            % A struct and a cell must fail the conversion to double.
            tc.verifyError(@() coa.orbit.cr3bp(wrong_type_state, 0.01), ...
                           'MATLAB:validation:UnableToConvert');
        end

        function rejectsMuOfWrongSize(tc, wrong_size_mu)
            % mu as a vector or empty must fail the size check: it must be a scalar.
            x = [0.3; 0.2; 0.1; 0.01; -0.03; 0.04];

            tc.verifyError(@() coa.orbit.cr3bp(x, wrong_size_mu), ...
                           'MATLAB:validation:IncompatibleSize');
        end

        function rejectsMuOfWrongType(tc, wrong_type_mu)
            % mu as a struct or a cell must fail the conversion to double.
            x = [0.3; 0.2; 0.1; 0.01; -0.03; 0.04];

            tc.verifyError(@() coa.orbit.cr3bp(x, wrong_type_mu), ...
                           'MATLAB:validation:UnableToConvert');
        end

        function rejectsTooFewInputs(tc)
            % Calling without mu must error rather than assume a mass ratio.
            tc.verifyError(@() coa.orbit.cr3bp([0.3; 0.2; 0.1; 0; 0; 0]), ...
                           'MATLAB:minrhs');
        end

        function rejectsTooManyInputs(tc)
            % A third input argument must error.
            tc.verifyError(@() coa.orbit.cr3bp(zeros(6, 1), 0.01, 1), ...
                           'MATLAB:TooManyInputs');
        end

        % (2) Output handling via nargout

        function singleOutputIsAcceleration(tc, state, mu)
            % With one output requested, the result is the 3x1 acceleration.
            a = coa.orbit.cr3bp(state, mu);

            tc.verifySize(a, [3, 1]);
        end

        function derivativeOutputsAreThreeByThree(tc, state, mu)
            % With three outputs, the acceleration is 3x1 and both partials are 3x3.
            [a, da_dp, da_dv] = coa.orbit.cr3bp(state, mu);

            tc.verifySize(a, [3, 1]);
            tc.verifySize(da_dp, [3, 3]);
            tc.verifySize(da_dv, [3, 3]);
        end

        function twoOutputsMatchThreeOutputs(tc, state, mu)
            % The partials are computed only when requested, so a and da_dp must be
            % identical whether or not da_dv is also requested.
            [a2, da_dp2] = coa.orbit.cr3bp(state, mu);
            [a3, da_dp3, ~] = coa.orbit.cr3bp(state, mu);

            tc.verifyEqual(a2, a3);
            tc.verifyEqual(da_dp2, da_dp3);
        end

        function accelerationIndependentOfNargout(tc, state, mu)
            % The acceleration must be identical whether or not partials are requested.
            a1 = coa.orbit.cr3bp(state, mu);
            [a2, ~, ~] = coa.orbit.cr3bp(state, mu);

            tc.verifyEqual(a2, a1);
        end

        function rejectsMoreThanThreeOutputs(tc)
            % Requesting three outputs is valid; four is not.
            tc.verifyError(@() requestFour(), 'MATLAB:TooManyOutputs');
        end

        function velocityPartialIsCoriolisTerm(tc, state, mu)
            % In the rotating frame only the Coriolis term depends on velocity, so
            % da_dv must equal it exactly for every state and mu.
            [~, ~, da_dv] = coa.orbit.cr3bp(state, mu);
            % Coriolis term: -2*skew([0; 0; 1])
            tc.verifyEqual(da_dv, -2 * coa.util.skew([0; 0; 1]));
        end

        % (3) Partials vs. central finite differences of the acceleration

        function positionPartialMatchesCentralDifference(tc, state, mu)
            % da_dp against a central-difference Jacobian of the acceleration in
            % position, over three mass ratios and three states.
            [~, da_dp] = coa.orbit.cr3bp(state, mu);
            accel = @(r) coa.orbit.cr3bp([r; state(4:6)], mu);
            da_dp_fd = centralDifferenceJacobian(accel, state(1:3));

            tc.verifyEqual(da_dp, da_dp_fd, "AbsTol", 1e-6, "RelTol", 1e-6);
        end

        function velocityPartialMatchesCentralDifference(tc, state, mu)
            % da_dv against a central-difference Jacobian of the acceleration in
            % velocity, over three mass ratios and three states.
            [~, ~, da_dv] = coa.orbit.cr3bp(state, mu);
            accel = @(v) coa.orbit.cr3bp([state(1:3); v], mu);
            da_dv_fd = centralDifferenceJacobian(accel, state(4:6));

            tc.verifyEqual(da_dv, da_dv_fd, "AbsTol", 1e-6, "RelTol", 1e-6);
        end

    end
end

function requestFour()
    % Request one more output than coa.orbit.cr3bp has.
    [~, ~, ~, ~] = coa.orbit.cr3bp(zeros(6, 1) + 0.5, 0.01);
end
