% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        CentralDifferenceToleranceTest < matlab.unittest.TestCase
    % Tests for the test-support finite-difference tools
    % centralDifferenceTolerance and verifyCentralDifferenceJacobian.

    methods (Test)

        function boundsTruncationErrorOfSine(tc)
            % With a step of 1e-3 truncation dominates: the derivative of sin at
            % 0.7 errs by about h^2 / 6 * cos(0.7). The tolerance must cover that
            % error, within its safety factor of 10 and no further.
            x = 0.7;
            step = 1e-3;
            numeric = centralDifferenceJacobian(@sin, x, "step", step);
            error_size = abs(numeric - cos(x));
            tolerance = centralDifferenceTolerance(@sin, x, "step", step);

            tc.verifyGreaterThan(tolerance, error_size);
            tc.verifyLessThan(tolerance, 20 * error_size);
        end

        function failsAJacobianOffByOnePartInAMillion(tc)
            % A CR3BP position Jacobian scaled by 1 + 1e-6 must fall outside the
            % tolerance, and the exact one inside it.
            state = [0.3; 0.2; 0.1; 0.01; -0.03; 0.04];
            mu = coa.orbit.earthMoonMassRatio();
            [~, da_dp] = coa.orbit.cr3bp(state, mu);
            accel = @(r) coa.orbit.cr3bp([r; state(4:6)], mu);

            tc.verifyTrue(withinTolerance(da_dp, accel, state(1:3)));
            tc.verifyFalse(withinTolerance(da_dp * (1 + 1e-6), accel, state(1:3)));
        end

    end
end

function within = withinTolerance(jacobian, f, x)
    % Whether jacobian passes the check verifyCentralDifferenceJacobian makes.
    import matlab.unittest.constraints.AbsoluteTolerance
    import matlab.unittest.constraints.IsEqualTo
    step = 1e-6;
    numeric = centralDifferenceJacobian(f, x, "step", step);
    tolerance = centralDifferenceTolerance(f, x, "step", step);
    within = IsEqualTo(numeric, "Within", AbsoluteTolerance(tolerance)). ...
        satisfiedBy(jacobian);
end
