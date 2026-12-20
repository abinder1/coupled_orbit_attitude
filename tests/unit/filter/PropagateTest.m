% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PropagateTest < matlab.unittest.TestCase
    % Tests for coa.filter.propagate, coa.filter.processNoise and
    % coa.tether.threeBodyRhs (eq:pf-covariance-propagation,
    % eq:pf-covariance-propagation-physical, eq:pf-noise-tether-inputs,
    % eq:pf-noise-common-inputs, eq:pf-fixed-scale-diffusion, eq:pf-noise-psd,
    % eq:pf-state-derivative, eq:pf-state-jacobian)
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

        function stateAndCovarianceMapPreserveCrossTerms(tc)
            % J maps each body's pulsating state as emframe's independent converter
            % does, and a covariance with position-velocity cross terms maps to rotating
            % and back through J without losing them.
            in = testInputs.pulsatingTether();
            jacobian = @coa.frame.pulsatingThreeBodyJacobian;
            J = jacobian(in.frame.separation, in.frame.separation_rate);
            rotating = J * in.state;
            convert = @emframe.orbit.pulsatingToRotating;

            for body = 1:3
                rows = coa.util.bodyRows(body);
                expected = convert(in.state(rows), in.frame.separation, ...
                                   in.frame.separation_rate);
                tc.verifyEqual(rotating(rows), expected, 'AbsTol', 1e-14);
            end

            A = reshape(sin(1:324), 18, 18);
            P = A * A';
            converted = (J \ P) / J';

            tc.verifyEqual(J * converted * J', P, 'AbsTol', 1e-11);
            tc.verifyEqual((J \ A) * (J \ A)', converted, 'AbsTol', 1e-11);
            tc.verifyGreaterThan(norm(converted(1:9, 10:18), 'fro'), 1e-2);
        end

        function noiseMatchesIndependentFixedScaleModel(tc)
            % With P = 0 the derivative is the process noise alone; mapped by J it must
            % match the independent fixed-scale reference, and its mass-weighted bodies
            % 1-2 velocity block must equal common_acceleration_psd * I.
            in = testInputs.pulsatingTether();
            jacobian = @coa.frame.pulsatingThreeBodyJacobian;
            J = jacobian(in.frame.separation, in.frame.separation_rate);
            rotating = J * in.state;
            P = zeros(18);
            spring = struct('initial_length', in.reference.length, ...
                            'stiffness', in.reference.stiffness, ...
                            'damping', in.reference.damping);
            reference_fn = @tetheredThreeBodyEkfPropagation;
            fixed_model = struct('mass_2_fraction', in.eta, ...
                                 'tether_length_rate', 0, ...
                                 'accel_fn', in.free, 'spring_damper', spring, ...
                                 'process_noise', in.noise);
            fixed = reference_fn(0.3, [rotating; P(:)], fixed_model);
            fixed_noise = reshape(fixed(19:end), 18, 18);
            propagate = @coa.filter.propagate;
            pulsating = propagate(0.3, [in.state; P(:)], in.eta, in.frame, ...
                                  in.reference, in.free, in.noise);
            actual = reshape(pulsating(19:end), 18, 18);

            tc.verifyEqual(J * actual * J', fixed_noise, 'AbsTol', 1e-12);
            com = [zeros(3, 9), (1 - in.eta) * eye(3), in.eta * eye(3), zeros(3)];

            tc.verifyEqual(com * fixed_noise * com', ...
                           in.noise.common_acceleration_psd * eye(3), ...
                           'AbsTol', 1e-12);
        end

        function covarianceDerivativeIncludesDynamicsAndTransformedNoise(tc)
            % P_dot must equal F*P + P*F' plus the noise term, with F from threeBodyRhs
            % and the noise term taken from a call with P = 0.
            in = testInputs.pulsatingTether();
            A = reshape(sin(1:324), 18, 18);
            P = A * A';
            rhs = @coa.filter.propagate;
            derivative = rhs(0.3, [in.state; P(:)], in.eta, in.frame, ...
                             in.reference, in.free, in.noise);
            [~, F] = coa.tether.threeBodyRhs(0.3, in.state, in.eta, ...
                                             in.frame, in.reference, in.free);
            zero = zeros(18);
            noise_only = rhs(0.3, [in.state; zero(:)], in.eta, in.frame, ...
                             in.reference, in.free, in.noise);
            expected = F * P + P * F' + reshape(noise_only(19:end), 18, 18);

            tc.verifyEqual(reshape(derivative(19:end), 18, 18), expected, ...
                           'AbsTol', 1e-12);
        end

        function circularMatchedModelPropagationAndUpdate(tc)
            % On a circular frame (unit separation, no rates), coa.filter.propagate
            % with a growing reference length must reproduce the fixed-scale
            % reference propagation; an update with a direct measurement of that
            % truth then shrinks the covariance.
            in = testInputs.pulsatingTether();
            in.frame = struct('separation', 1, 'separation_rate', 0, ...
                              'separation_accel', 0);
            in.reference.acceleration = 0;
            in.noise.common_acceleration_psd = 0;
            time = 0.02;
            spring = struct('initial_length', in.reference.length, ...
                            'stiffness', in.reference.stiffness, ...
                            'damping', in.reference.damping);
            P = 1e-5 * eye(18);
            reference_fn = @tetheredThreeBodyEkfPropagation;
            fixed_model = struct('mass_2_fraction', in.eta, ...
                                 'tether_length_rate', in.reference.rate, ...
                                 'accel_fn', in.free, 'spring_damper', spring, ...
                                 'process_noise', in.noise);
            fixed_rhs = @(t, x) reference_fn(t, x, fixed_model);
            pulsating_rhs = @(t, x) matchedRhs(t, x, in);
            fixed = ode113(fixed_rhs, [0, time], [in.state; P(:)], ...
                           odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
            pulsating = ode113(pulsating_rhs, [0, time], [in.state; P(:)], ...
                               odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
            tc.verifyEqual(pulsating.y(:, end), fixed.y(:, end), 'AbsTol', 1e-10);
            prior = pulsating.y(1:18, end);
            covariance = reshape(pulsating.y(19:end, end), 18, 18);
            observation = fixed.y(1:18, end);
            model = @(x) identityMeasurement(x);
            [posterior, updated] = coa.filter.ekfUpdate(prior, covariance, ...
                                                        observation, model);
            tc.verifyEqual(posterior, observation, 'AbsTol', 1e-10);
            tc.verifyLessThan(trace(updated), trace(covariance));
        end

        function rejectsInvalidNoise(tc)
            % Negative common-acceleration or tension PSDs must error, and coincident
            % bodies 1 and 2 raise processNoise's Coincident error.
            in = testInputs.pulsatingTether();
            P = eye(18);
            in.noise.common_acceleration_psd = -1;
            rhs = @coa.filter.propagate;

            tc.verifyError(@() rhs(0, [in.state; P(:)], in.eta, in.frame, ...
                                   in.reference, in.free, in.noise), ...
                           'MATLAB:propagate:expectedNonnegative');
            in.noise.common_acceleration_psd = 0;
            in.noise.tension_psd = -1;

            tc.verifyError(@() rhs(0, [in.state; P(:)], in.eta, in.frame, ...
                                   in.reference, in.free, in.noise), ...
                           'MATLAB:processNoise:expectedNonnegative');
            in.noise.tension_psd = 0;
            in.state(4:6) = in.state(1:3);
            process_noise = @coa.filter.processNoise;

            tc.verifyError(@() process_noise(in.state, in.eta, in.noise), ...
                           'coa:filter:processNoise:Coincident');
        end

    end
end

function derivative = matchedRhs(time, packed, model)
    % coa.filter.propagate with the reference length advanced in time, matching the
    % truth model. model is a testInputs.pulsatingTether struct, whose eta, frame,
    % reference, free and noise fields are propagate's inputs.
    reference = model.reference;
    reference.length = reference.length + time * reference.rate;
    rhs = @coa.filter.propagate;
    derivative = rhs(time, packed, model.eta, model.frame, reference, model.free, ...
                     model.noise);
end

function [measurement, jacobian, covariance] = identityMeasurement(state)
    % Direct measurement of the whole state with 1e-4 * I noise.
    measurement = state;
    jacobian = eye(18);
    covariance = 1e-4 * eye(18);
end
