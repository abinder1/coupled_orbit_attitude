% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PulsatingCr3bpTest < matlab.unittest.TestCase
    % Tests for coa.orbit.pulsatingCr3bp (eq:pf-pulsating-cr3bp)
    properties (Constant)
        mu = coa.orbit.earthMoonMassRatio()
        state = [0.83; 0.02; 0.12; 0.01; 0.24; -0.03]
    end

    methods (Test)

        function reducesToCr3bpAtUnitConstantRate(tc)
            % At rate 1 and rate_dot 0 the pulsating frame is the classical rotating
            % frame, so the acceleration and Jacobians must equal coa.orbit.cr3bp's.
            [a, a_dp, a_dv] = coa.orbit.pulsatingCr3bp(tc.state, tc.mu, 1, 0);
            [expected, expected_dp, expected_dv] = coa.orbit.cr3bp(tc.state, tc.mu);

            tc.verifyEqual(a, expected, 'AbsTol', 1e-15);
            tc.verifyEqual(a_dp, expected_dp, 'AbsTol', 1e-15);
            tc.verifyEqual(a_dv, expected_dv, 'AbsTol', 1e-15);
        end

        function obeysCr3bpInKeplerScaledTime(tc)
            % With u = v / n, d(rho)/d(lambda) = u and d^2(rho)/d(lambda)^2 =
            % (d^2(rho)/dt^2 - n_dot * u) / n^2 must be the CR3BP acceleration.
            rate = 1.07;
            rate_dot = -0.04;
            a = coa.orbit.pulsatingCr3bp(tc.state, tc.mu, rate, rate_dot);
            u = tc.state(4:6) / rate;
            kepler_accel = (a - rate_dot * u) / rate^2;

            tc.verifyEqual(kepler_accel, coa.orbit.cr3bp([tc.state(1:3); u], tc.mu), ...
                           'AbsTol', 1e-14);
        end

        function jacobiansMatchFiniteDifferences(tc)
            % At a nonunit, changing rate, the analytic position and velocity Jacobians
            % must match a central-difference Jacobian of the acceleration.
            rate = 1.07;
            rate_dot = -0.04;
            accel = @(x) coa.orbit.pulsatingCr3bp(x, tc.mu, rate, rate_dot);
            [~, a_dp, a_dv] = coa.orbit.pulsatingCr3bp(tc.state, tc.mu, rate, rate_dot);
            numeric = centralDifferenceJacobian(accel, tc.state, "step", 1e-6);

            tc.verifyEqual([a_dp, a_dv], numeric, 'AbsTol', 1e-7, 'RelTol', 1e-7);
        end

        function rejectsNonpositiveRate(tc)
            % A zero Kepler rate must fail the mustBePositive validator.
            tc.verifyError(@() coa.orbit.pulsatingCr3bp(tc.state, tc.mu, 0, 0), ...
                           'MATLAB:validators:mustBePositive');
        end

    end
end
