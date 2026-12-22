% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        TetheredThreeBodyEkfPropagationCovarianceTest < ...
        testInputs.TetheredReferenceParameters
    % Tests for the fixed-scale reference tetheredThreeBodyEkfPropagation: the
    % linearized dynamics F and the covariance propagation (eq:lyapunov).
    % Its sweeps come from testInputs.TetheredReferenceParameters.

    properties (Constant)
        % Fixes randomCovariance's matrix, so every run checks the same one.
        seed = 7
    end

    methods (Test)

        % (4) Linearized dynamics F, via the zero-noise covariance derivative

        function dynamicsJacobianMatchesCentralDifference(tc, state, ...
                                                          mass_2_fraction, ...
                                                          tether_length_rate)
            % The analytic F inside the zero-noise covariance rate must match F from
            % central differences of the state-only derivative, over all the sweeps.
            inputs = testInputs.tetheredEkfInputs();
            model = inputs.model;
            model.mass_2_fraction = mass_2_fraction;
            model.tether_length_rate = tether_length_rate;
            [jacobian_fd, tolerance] = recoverDynamicsJacobian(state, model);

            % With P = I and no process noise, P_dot = F + F'.
            packed = [state; reshape(eye(18), [], 1)];
            model.process_noise = inputs.no_noise;
            d = tetheredThreeBodyEkfPropagation(0, packed, model);
            covariance_derivative = reshape(d(19:end), [18, 18]);

            % F + F' adds two finite-difference errors.
            tc.verifyEqual(covariance_derivative, jacobian_fd + jacobian_fd', ...
                           "AbsTol", 2 * tolerance);
        end

        function dynamicsJacobianHasKinematicStructure(tc, state)
            % Top-right 9x9 block of F is I, top-left is 0: positions are
            % driven only by velocities.
            inputs = testInputs.tetheredEkfInputs();
            [jacobian, tolerance] = recoverDynamicsJacobian(state, inputs.model);

            tc.verifyEqual(jacobian(1:9, 1:9), zeros(9), "AbsTol", tolerance);
            tc.verifyEqual(jacobian(1:9, 10:18), eye(9), "AbsTol", tolerance);
        end

        function dynamicsJacobianDecouplesBody3(tc, state)
            % Body 3 is not on the tether, so the central-difference F must have zero
            % blocks between body 3's rows and those of bodies 1 and 2, both ways.
            inputs = testInputs.tetheredEkfInputs();
            [jacobian, tolerance] = recoverDynamicsJacobian(state, inputs.model);
            body_3 = [7:9, 16:18];
            tethered = [1:6, 10:15];

            tc.verifyEqual(jacobian(body_3, tethered), zeros(6, 12), ...
                           "AbsTol", tolerance);
            tc.verifyEqual(jacobian(tethered, body_3), zeros(12, 6), ...
                           "AbsTol", tolerance);
        end

        % (5) Covariance propagation

        function covarianceDerivativeMatchesLyapunovEquation(tc, state, ...
                                                             mass_2_fraction, ...
                                                             tether_length_rate)
            % For a fixed SPD P, P_dot must equal F*P + P*F' + G*Q*G' (eq:lyapunov),
            % with F from central differences and G*Q*G' rebuilt independently from
            % the noise equations of ekf_equations.tex.
            inputs = testInputs.tetheredEkfInputs();
            noise = inputs.noise;
            covariance = randomCovariance();
            model = inputs.model;
            model.mass_2_fraction = mass_2_fraction;
            model.tether_length_rate = tether_length_rate;
            model.process_noise = noise;

            d = tetheredThreeBodyEkfPropagation(0, [state; covariance(:)], model);
            covariance_derivative = reshape(d(19:end), [18, 18]);

            [jacobian, tolerance] = recoverDynamicsJacobian(state, model);
            expected = jacobian * covariance + covariance * jacobian' + ...
                       independentNoiseCovariance(state, mass_2_fraction, noise);

            % An error of about tolerance in each entry of F moves an entry of
            % F*P, and of P*F', by about tolerance times P's largest absolute
            % column sum (norm(P, 1)).
            tc.verifyEqual(covariance_derivative, expected, ...
                           "AbsTol", 2 * tolerance * norm(covariance, 1));
        end

        function covarianceDerivativeIsSymmetric(tc, state)
            % F*P + P*F' + Q is symmetric for symmetric P and Q, so any asymmetry in the
            % rate for a random SPD P would be an indexing or transpose error.
            inputs = testInputs.tetheredEkfInputs();
            model = inputs.model;
            model.process_noise = inputs.noise;
            covariance = randomCovariance();
            d = tetheredThreeBodyEkfPropagation(0, [state; covariance(:)], model);
            covariance_derivative = reshape(d(19:end), [18, 18]);

            % 100 eps of the matrix's norm covers the rounding of F*P + P*F'.
            rounding = 100 * eps;
            tc.verifyEqual(covariance_derivative, covariance_derivative', ...
                           "AbsTol", rounding * norm(covariance_derivative));
        end

        function zeroCovarianceGivesProcessNoiseOnly(tc, state, mass_2_fraction)
            % With P = 0 the F terms vanish, so P_dot must equal G*Q*G' rebuilt
            % independently from the noise equations of ekf_equations.tex.
            inputs = testInputs.tetheredEkfInputs();
            noise = inputs.noise;
            model = inputs.model;
            model.mass_2_fraction = mass_2_fraction;
            model.process_noise = noise;
            d = tetheredThreeBodyEkfPropagation(0, [state; zeros(324, 1)], model);
            covariance_derivative = reshape(d(19:end), [18, 18]);
            expected = independentNoiseCovariance(state, mass_2_fraction, noise);

            tc.verifyEqual(covariance_derivative, expected, "AbsTol", 1e-12);
        end

        function processNoiseIsPositiveSemidefinite(tc, state)
            % With P = 0, P_dot is G*Q*G' alone, positive semidefinite for nonnegative
            % PSDs, so its eigenvalues may dip below zero only by roundoff.
            inputs = testInputs.tetheredEkfInputs();
            model = inputs.model;
            model.process_noise = inputs.noise;
            d = tetheredThreeBodyEkfPropagation(0, [state; zeros(324, 1)], model);
            noise_covariance = reshape(d(19:end), [18, 18]);

            tc.verifyGreaterThanOrEqual(min(eig(noise_covariance)), -1e-14);
        end

        function eachPsdScalesItsOwnContribution(tc, state)
            % Doubling one PSD must change only that source's contribution.
            inputs = testInputs.tetheredEkfInputs();
            noise = inputs.noise;
            packed = [state; zeros(324, 1)];
            base = noiseTerm(packed, noise);

            for field = ["tension_psd", "transverse_psd", "body_3_acceleration_psd"]
                doubled = noise;
                doubled.(field) = 2 * noise.(field);
                zeroed = noise;
                zeroed.(field) = 0;
                only_this = base - noiseTerm(packed, zeroed);

                tc.verifyEqual(noiseTerm(packed, doubled), base + only_this, ...
                               "AbsTol", 1e-14);
            end
        end

        function transverseNoiseHasNoRadialComponent(tc, state)
            % P_perp * e = 0, so transverse noise must not drive the
            % relative acceleration along the tether (eq:pf-noise-tether-inputs,
            % docs/derivations/pulsating_filter.tex).
            inputs = testInputs.tetheredEkfInputs();
            only_transverse = struct("tension_psd", 0, "transverse_psd", 1, ...
                                     "body_3_acceleration_psd", 0, ...
                                     "common_acceleration_psd", 0);
            noise_covariance = noiseTerm([state; zeros(324, 1)], only_transverse);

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
            % With only tension noise, body 1's velocity noise must lie along the
            % tether: its projection onto the plane normal to the tether must be zero.
            inputs = testInputs.tetheredEkfInputs();
            only_tension = struct("tension_psd", 1, "transverse_psd", 0, ...
                                  "body_3_acceleration_psd", 0, ...
                                  "common_acceleration_psd", 0);
            noise_covariance = noiseTerm([state; zeros(324, 1)], only_tension);

            tether_direction = state(4:6) - state(1:3);
            tether_direction = tether_direction / norm(tether_direction);
            transverse_basis = null(tether_direction');
            body_1_noise = noise_covariance(10:12, 10:12);

            % 100 eps of the noise block's norm covers the rounding of the
            % projection, whatever the size of the configured PSDs.
            rounding = 100 * eps;
            tc.verifyEqual(transverse_basis' * body_1_noise * transverse_basis, ...
                           zeros(2), "AbsTol", rounding * norm(body_1_noise));
        end

        function body3NoiseOnlyEntersBody3Velocity(tc, state)
            % A body-3 acceleration PSD of 2 alone must give exactly 2*I in body 3's
            % velocity block and zero everywhere else, since body 3 has no tether.
            inputs = testInputs.tetheredEkfInputs();
            only_body_3 = struct("tension_psd", 0, "transverse_psd", 0, ...
                                 "body_3_acceleration_psd", 2, ...
                                 "common_acceleration_psd", 0);
            noise_covariance = noiseTerm([state; zeros(324, 1)], only_body_3);

            expected = zeros(18);
            expected(16:18, 16:18) = 2 * eye(3);

            tc.verifyEqual(noise_covariance, expected, "AbsTol", 1e-14);
        end

        function commonNoiseDrivesBothEndpointsEqually(tc, state)
            % Common acceleration noise of PSD 2 must add the same 2*I to both tethered
            % bodies' velocity blocks and their cross block; a negative PSD must error.
            inputs = testInputs.tetheredEkfInputs();
            noise = struct("tension_psd", 0, "transverse_psd", 0, ...
                           "body_3_acceleration_psd", 0, ...
                           "common_acceleration_psd", 2);
            actual = noiseTerm([state; zeros(324, 1)], noise);
            shape = [zeros(9, 3); eye(3); eye(3); zeros(3)];

            tc.verifyEqual(actual, 2 * (shape * shape'), "AbsTol", 1e-14);
            noise.common_acceleration_psd = -1;

            tc.verifyError(@() noiseTerm([state; zeros(324, 1)], noise), ...
                           'MATLAB:processNoise:expectedNonnegative');
        end

    end
end

function covariance = randomCovariance()
    % Deterministic, symmetric positive definite.
    seed = TetheredThreeBodyEkfPropagationCovarianceTest.seed;
    generator = RandStream("mt19937ar", "Seed", seed);
    factor = randn(generator, 18);
    covariance = 1e-3 * (factor * factor' + 18 * eye(18));
end

function [jacobian, tolerance] = recoverDynamicsJacobian(state, model)
    % F by central differences of the state-only derivative, independent of
    % the analytic Jacobians used in the covariance path, and the error
    % bound of each entry (centralDifferenceTolerance).
    f = @(x) tetheredThreeBodyEkfPropagation(0, x, model);
    step = 1e-6;
    jacobian = centralDifferenceJacobian(f, state, "step", step);
    tolerance = centralDifferenceTolerance(f, state, "step", step);
end

function noise_covariance = independentNoiseCovariance(state, mass_2_fraction, noise)
    % G*Q*G' built directly from eq:radial-noise and eq:transverse-noise of
    % ekf_equations.tex, plus white acceleration on body 3.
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

function noise_covariance = noiseTerm(packed, noise)
    % Covariance rate from noise alone, read from the packed derivative, for
    % the fixture model with process noise noise.
    inputs = testInputs.tetheredEkfInputs();
    model = inputs.model;
    model.process_noise = noise;
    d = tetheredThreeBodyEkfPropagation(0, packed, model);
    noise_covariance = reshape(d(19:end), [18, 18]);
end
