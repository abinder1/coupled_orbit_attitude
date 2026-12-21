% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        ThreeBodyRhsTest < matlab.unittest.TestCase
    % Tests for coa.tether.threeBodyRhs (eq:pf-state-derivative,
    % eq:pf-state-jacobian)
    methods (Test)

        function fullJacobianMatchesFiniteDifferences(tc)
            % The analytic 18x18 Jacobian of threeBodyRhs against a central-difference
            % Jacobian of its state derivative, step 1e-6.
            in = testInputs.pulsatingTether();
            rhs = @coa.tether.threeBodyRhs;
            [~, jacobian] = rhs(0.3, in.state, in.eta, in.frame, in.reference, ...
                                in.free);
            rhs_of = @(x) rhs(0.3, x, in.eta, in.frame, in.reference, in.free);
            numeric = centralDifferenceJacobian(rhs_of, in.state, "step", 1e-6);

            tc.verifyEqual(jacobian, numeric, 'AbsTol', 1e-7, 'RelTol', 1e-7);
        end

    end
end
