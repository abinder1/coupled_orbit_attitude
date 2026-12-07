% Copyright (c) 2026 Andrew Binder

classdef PulsatingCr3bpTest < matlab.unittest.TestCase
    % Tests for coa.orbit.pulsatingCr3bp (eq:pf-pulsating-cr3bp)
    methods (TestMethodSetup)

        function addToolboxPath(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            tc.addTeardown(@path, original_path);
        end

    end

    properties (Constant)
        mu = 0.012150584
        state = [0.83; 0.02; 0.12; 0.01; 0.24; -0.03]
    end

    methods (Test)

        function reducesToCr3bpAtUnitConstantRate(tc)
            % Check that it reduces to the CR3BP at a unit, constant rate.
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
            % Check that Jacobians match finite differences.
            rate = 1.07;
            rate_dot = -0.04;
            accel = @(x) coa.orbit.pulsatingCr3bp(x, tc.mu, rate, rate_dot);
            [~, a_dp, a_dv] = coa.orbit.pulsatingCr3bp(tc.state, tc.mu, rate, rate_dot);
            numeric = zeros(3, 6);
            step = 1e-6;

            for k = 1:6
                delta = zeros(6, 1);
                delta(k) = step;
                numeric(:, k) = (accel(tc.state + delta) - ...
                                 accel(tc.state - delta)) / (2 * step);
            end

            tc.verifyEqual([a_dp, a_dv], numeric, 'AbsTol', 1e-7, 'RelTol', 1e-7);
        end

        function rejectsNonpositiveRate(tc)
            % Check that it rejects nonpositive rate.
            tc.verifyError(@() coa.orbit.pulsatingCr3bp(tc.state, tc.mu, 0, 0), ...
                           'MATLAB:validators:mustBePositive');
        end

    end
end
