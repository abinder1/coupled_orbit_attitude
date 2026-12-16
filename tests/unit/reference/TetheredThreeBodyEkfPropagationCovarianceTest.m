% Copyright (c) 2026 Andrew Binder

classdef TetheredThreeBodyEkfPropagationCovarianceTest < matlab.unittest.TestCase
    % Tests for the fixed-scale reference tetheredThreeBodyEkfPropagation: the
    % linearized dynamics F and the covariance propagation (eq:lyapunov).
    % Its states are those of TetheredThreeBodyEkfPropagationStateTest.

    properties (TestParameter)
        mass_2_fraction = {0.1, 0.5, 0.9}
        tether_length_rate = {0, 0.05, -0.2}
        state = {
                 [0.3; 0.2; 0.1; 0.35; 0.1; 0.15; -0.5; 0.4; 0.2; ...
                  0.01; -0.03; 0.04; -0.02; 0.05; 0.0; 0.1; 0.0; -0.1], ...
                 [-0.8; 0.5; -0.2; -0.7; 0.45; -0.25; 0.6; -0.3; 0.1; ...
                  0.1; 0.2; -0.3; 0.0; 0.1; 0.2; -0.05; 0.15; 0.0]
                }
    end

    methods (TestMethodSetup)

        function addPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            addpath(fullfile(root, 'tests', 'reference'));
            addpath(fullfile(root, 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        % (4) Linearized dynamics F, via the zero-noise covariance derivative

        function dynamicsJacobianMatchesCentralDifference(tc, state, ...
                                                          mass_2_fraction, ...
                                                          tether_length_rate)
            % Check that dynamics Jacobian matches central difference.
            [~, ~, fn, ~, no_noise] = tetheredEkfInputs();
            jacobian_fd = recoverDynamicsJacobian(state, mass_2_fraction, ...
                                                  tether_length_rate, fn);

            % With P = I and no process noise, P_dot = F + F'.
            packed = [state; reshape(eye(18), [], 1)];
            d = tetheredEkf(0, packed, mass_2_fraction, tether_length_rate, fn, ...
                            no_noise);
            covariance_derivative = reshape(d(19:end), [18, 18]);

            tc.verifyEqual(covariance_derivative, jacobian_fd + jacobian_fd', ...
                           "AbsTol", 1e-6, "RelTol", 1e-6);
        end

        function dynamicsJacobianHasKinematicStructure(tc, state)
            % Top-right 9x9 block of F is I, top-left is 0: positions are
            % driven only by velocities.
            [~, ~, fn] = tetheredEkfInputs();
            jacobian = recoverDynamicsJacobian(state, 0.3, 0.1, fn);

            tc.verifyEqual(jacobian(1:9, 1:9), zeros(9), "AbsTol", 1e-8);
            tc.verifyEqual(jacobian(1:9, 10:18), eye(9), "AbsTol", 1e-8);
        end

        function dynamicsJacobianDecouplesBody3(tc, state)
            % Check that dynamics Jacobian decouples body 3.
            [~, ~, fn] = tetheredEkfInputs();
            jacobian = recoverDynamicsJacobian(state, 0.3, 0.1, fn);
            body_3 = [7:9, 16:18];
            tethered = [1:6, 10:15];

            tc.verifyEqual(jacobian(body_3, tethered), zeros(6, 12), "AbsTol", 1e-8);
            tc.verifyEqual(jacobian(tethered, body_3), zeros(12, 6), "AbsTol", 1e-8);
        end

        % (5) Covariance propagation

        function covarianceDerivativeMatchesLyapunovEquation(tc, state, ...
                                                             mass_2_fraction, ...
                                                             tether_length_rate)
            % Check that covariance derivative matches Lyapunov equation.
            [~, ~, fn, noise] = tetheredEkfInputs();
            covariance = randomCovariance();

            d = tetheredEkf(0, [state; covariance(:)], mass_2_fraction, ...
                            tether_length_rate, fn, noise);
            covariance_derivative = reshape(d(19:end), [18, 18]);

            jacobian = recoverDynamicsJacobian(state, mass_2_fraction, ...
                                               tether_length_rate, fn);
            expected = jacobian * covariance + covariance * jacobian' + ...
                       independentNoiseCovariance(state, mass_2_fraction, noise);

            % Tolerance reflects the finite-difference error in F.
            tc.verifyEqual(covariance_derivative, expected, ...
                           "AbsTol", 1e-8, "RelTol", 1e-6);
        end

        function covarianceDerivativeIsSymmetric(tc, state)
            % Check that covariance derivative is symmetric.
            [~, ~, fn, noise] = tetheredEkfInputs();
            covariance = randomCovariance();
            d = tetheredEkf(0, [state; covariance(:)], 0.3, 0.1, fn, noise);
            covariance_derivative = reshape(d(19:end), [18, 18]);

            tc.verifyEqual(covariance_derivative, covariance_derivative', ...
                           "AbsTol", 1e-12);
        end

        function zeroCovarianceGivesProcessNoiseOnly(tc, state, mass_2_fraction)
            % Check that zero covariance gives process noise only.
            [~, ~, fn, noise] = tetheredEkfInputs();
            d = tetheredEkf(0, [state; zeros(324, 1)], mass_2_fraction, 0.1, fn, noise);
            covariance_derivative = reshape(d(19:end), [18, 18]);
            expected = independentNoiseCovariance(state, mass_2_fraction, noise);

            tc.verifyEqual(covariance_derivative, expected, "AbsTol", 1e-12);
        end

        function processNoiseIsPositiveSemidefinite(tc, state)
            % Check that process noise is positive semidefinite.
            [~, ~, fn, noise] = tetheredEkfInputs();
            d = tetheredEkf(0, [state; zeros(324, 1)], 0.3, 0.1, fn, noise);
            noise_covariance = reshape(d(19:end), [18, 18]);

            tc.verifyGreaterThanOrEqual(min(eig(noise_covariance)), -1e-14);
        end

        function eachPsdScalesItsOwnContribution(tc, state)
            % Doubling one PSD must change only that source's contribution.
            [~, ~, fn, noise] = tetheredEkfInputs();
            packed = [state; zeros(324, 1)];
            base = noiseTerm(packed, fn, noise);

            for field = ["tension_psd", "transverse_psd", "body_3_acceleration_psd"]
                doubled = noise;
                doubled.(field) = 2 * noise.(field);
                zeroed = noise;
                zeroed.(field) = 0;
                only_this = base - noiseTerm(packed, fn, zeroed);

                tc.verifyEqual(noiseTerm(packed, fn, doubled), base + only_this, ...
                               "AbsTol", 1e-14);
            end
        end

        function transverseNoiseHasNoRadialComponent(tc, state)
            % P_perp * e = 0, so transverse noise must not drive the
            % relative acceleration along the tether (eq:pf-noise-tether-inputs,
            % docs/derivations/pulsating_filter.tex).
            [~, ~, fn] = tetheredEkfInputs();
            only_transverse = struct("tension_psd", 0, "transverse_psd", 1, ...
                                     "body_3_acceleration_psd", 0);
            noise_covariance = noiseTerm([state; zeros(324, 1)], fn, only_transverse);

            tether_direction = state(4:6) - state(1:3);
            tether_direction = tether_direction / norm(tether_direction);
            relative_map = [-eye(3), eye(3)];
            velocity_rows = 10:15;
            relative_noise = relative_map * ...
                noise_covariance(velocity_rows, velocity_rows) * relative_map';
            tc.verifyEqual(tether_direction' * relative_noise * tether_direction, ...
                           0, "AbsTol", 1e-14);
        end

        function tensionNoiseIsAlongTether(tc, state)
            % Check that tension noise is along tether.
            [~, ~, fn] = tetheredEkfInputs();
            only_tension = struct("tension_psd", 1, "transverse_psd", 0, ...
                                  "body_3_acceleration_psd", 0);
            noise_covariance = noiseTerm([state; zeros(324, 1)], fn, only_tension);

            tether_direction = state(4:6) - state(1:3);
            tether_direction = tether_direction / norm(tether_direction);
            transverse_basis = null(tether_direction');
            body_1_noise = noise_covariance(10:12, 10:12);

            tc.verifyEqual(transverse_basis' * body_1_noise * transverse_basis, ...
                           zeros(2), "AbsTol", 1e-14);
        end

        function body3NoiseOnlyEntersBody3Velocity(tc, state)
            % Check that body 3 noise only enters body 3 velocity.
            [~, ~, fn] = tetheredEkfInputs();
            only_body_3 = struct("tension_psd", 0, "transverse_psd", 0, ...
                                 "body_3_acceleration_psd", 2);
            noise_covariance = noiseTerm([state; zeros(324, 1)], fn, only_body_3);

            expected = zeros(18);
            expected(16:18, 16:18) = 2 * eye(3);

            tc.verifyEqual(noise_covariance, expected, "AbsTol", 1e-14);
        end

        function commonNoiseDrivesBothEndpointsEqually(tc, state)
            % Check that common noise drives both endpoints equally.
            [~, ~, fn] = tetheredEkfInputs();
            noise = struct("tension_psd", 0, "transverse_psd", 0, ...
                           "body_3_acceleration_psd", 0, ...
                           "common_acceleration_psd", 2);
            actual = noiseTerm([state; zeros(324, 1)], fn, noise);
            shape = [zeros(9, 3); eye(3); eye(3); zeros(3)];

            tc.verifyEqual(actual, 2 * (shape * shape'), "AbsTol", 1e-14);
            noise.common_acceleration_psd = -1;

            tc.verifyError(@() noiseTerm([state; zeros(324, 1)], fn, noise), ...
                           ?MException);
        end

    end
end

function covariance = randomCovariance()
    % Deterministic, symmetric positive definite.
    generator = RandStream("mt19937ar", "Seed", 7);
    factor = randn(generator, 18);
    covariance = 1e-3 * (factor * factor' + 18 * eye(18));
end

function jacobian = recoverDynamicsJacobian(state, mass_2_fraction, ...
                                            tether_length_rate, fn)
    % F by central differences of the state-only derivative, independent of
    % the analytic Jacobians used in the covariance path.
    f = @(x) tetheredEkf(0, x, mass_2_fraction, tether_length_rate, fn);
    jacobian = centralDifferenceJacobian(f, state);
end

function noise_covariance = independentNoiseCovariance(state, mass_2_fraction, noise)
    % G*Q*G' built directly from Eqs. 20 and 26 of ekf_equations.tex.
    separation = state(4:6) - state(1:3);
    e = separation / norm(separation);
    projector = eye(3) - e * e';
    mass_1_fraction = 1 - mass_2_fraction;

    tension_shape = zeros(18, 1);
    tension_shape(10:12) = e / mass_1_fraction;
    tension_shape(13:15) = -e / mass_2_fraction;

    transverse_shape = zeros(18, 3);
    transverse_shape(10:12, :) = projector / mass_1_fraction;
    transverse_shape(13:15, :) = -projector / mass_2_fraction;

    body_3_shape = zeros(18, 3);
    body_3_shape(16:18, :) = eye(3);

    noise_covariance = ...
        noise.tension_psd * (tension_shape * tension_shape') + ...
        noise.transverse_psd * (transverse_shape * transverse_shape') + ...
        noise.body_3_acceleration_psd * (body_3_shape * body_3_shape');
end

function noise_covariance = noiseTerm(packed, fn, noise)
    % Covariance rate from noise alone, read from the packed derivative.
    d = tetheredEkf(0, packed, 0.3, 0.1, fn, noise);
    noise_covariance = reshape(d(19:end), [18, 18]);
end
