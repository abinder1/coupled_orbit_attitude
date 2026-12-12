% Copyright (c) 2026 Andrew Binder

classdef PropagateTest < matlab.unittest.TestCase
    % Tests for coa.filter.propagate, coa.filter.processNoise and
    % coa.tether.threeBodyRhs (eq:pf-covariance-propagation,
    % eq:pf-covariance-propagation-physical, eq:pf-noise-tether-inputs,
    % eq:pf-noise-common-inputs, eq:pf-fixed-scale-diffusion, eq:pf-noise-psd,
    % eq:pf-state-derivative, eq:pf-state-jacobian)
    methods (TestMethodSetup)

        function addPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            addpath(fullfile(root, 'tests', 'reference'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function processNoiseFactorReproducesCovariance(tc)
            % factor * factor' equals the covariance, with and without the
            % common term.
            [state, eta, ~, ~, ~, noise] = inputs();
            [covariance, factor] = coa.filter.processNoise(state, eta, noise);
            tc.verifySize(factor, [18, 10]);
            tc.verifyEqual(factor * factor', covariance, 'AbsTol', 1e-15);
            noise = rmfield(noise, 'common_acceleration_psd');
            [covariance, factor] = coa.filter.processNoise(state, eta, noise);
            tc.verifySize(factor, [18, 7]);
            tc.verifyEqual(factor * factor', covariance, 'AbsTol', 1e-15);
        end

        function fullJacobianMatchesFiniteDifferences(tc)
            % Check that full Jacobian matches finite differences.
            [state, eta, frame, reference, free] = inputs();
            rhs = @coa.tether.threeBodyRhs;
            [~, jacobian] = rhs(0.3, state, eta, frame, reference, free);
            numeric = zeros(18);
            step = 1e-6;

            for k = 1:18
                offset = zeros(18, 1);
                offset(k) = step;
                plus = rhs(0.3, state + offset, eta, frame, reference, free);
                minus = rhs(0.3, state - offset, eta, frame, reference, free);
                numeric(:, k) = (plus - minus) / (2 * step);
            end

            tc.verifyEqual(jacobian, numeric, 'AbsTol', 1e-7, 'RelTol', 1e-7);
        end

        function stateAndCovarianceMapPreserveCrossTerms(tc)
            % Check that state and covariance map preserve cross terms.
            [state, ~, frame] = inputs();
            jacobian = @coa.frame.pulsatingThreeBodyJacobian;
            J = jacobian(frame.separation, frame.separation_rate);
            rotating = J * state;
            convert = @emframe.orbit.pulsatingToRotating;

            for body = 1:3
                rows = coa.util.bodyRows(body);
                expected = convert(state(rows), frame.separation, ...
                                   frame.separation_rate);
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
            % Check that noise matches independent fixed scale model.
            [state, eta, frame, reference, free, noise] = inputs();
            jacobian = @coa.frame.pulsatingThreeBodyJacobian;
            J = jacobian(frame.separation, frame.separation_rate);
            rotating = J * state;
            P = zeros(18);
            spring = struct('initial_length', reference.length, ...
                            'stiffness', reference.stiffness, ...
                            'damping', reference.damping);
            old_fn = @tetheredThreeBodyEkfPropagation;
            old = old_fn(0.3, [rotating; P(:)], eta, 0, free, spring, noise);
            fixed_noise = reshape(old(19:end), 18, 18);
            new_fn = @coa.filter.propagate;
            new = new_fn(0.3, [state; P(:)], eta, frame, reference, free, noise);
            actual = reshape(new(19:end), 18, 18);

            tc.verifyEqual(J * actual * J', fixed_noise, 'AbsTol', 1e-12);
            com = [zeros(3, 9), (1 - eta) * eye(3), eta * eye(3), zeros(3)];

            tc.verifyEqual(com * fixed_noise * com', ...
                           noise.common_acceleration_psd * eye(3), 'AbsTol', 1e-12);
        end

        function covarianceDerivativeIncludesDynamicsAndTransformedNoise(tc)
            % Check that covariance derivative includes dynamics and transformed noise.
            [state, eta, frame, reference, free, noise] = inputs();
            A = reshape(sin(1:324), 18, 18);
            P = A * A';
            rhs = @coa.filter.propagate;
            packed = [state; P(:)];
            derivative = rhs(0.3, packed, eta, frame, reference, free, noise);
            [~, F] = coa.tether.threeBodyRhs(0.3, state, eta, ...
                                             frame, reference, free);
            zero = zeros(18);
            noise_only = rhs(0.3, [state; zero(:)], eta, frame, reference, free, noise);
            expected = F * P + P * F' + reshape(noise_only(19:end), 18, 18);

            tc.verifyEqual(reshape(derivative(19:end), 18, 18), expected, ...
                           'AbsTol', 1e-12);
        end

        function circularMatchedModelPropagationAndUpdate(tc)
            % Check propagation and update when the filter model matches a circular
            % truth.
            [state, eta, frame, reference, free, noise] = inputs();
            frame = struct('separation', 1, 'separation_rate', 0, ...
                           'separation_accel', 0);
            reference.acceleration = 0;
            noise.common_acceleration_psd = 0;
            time = 0.02;
            initial_length = reference.length;
            spring = struct('initial_length', initial_length, ...
                            'stiffness', reference.stiffness, ...
                            'damping', reference.damping);
            P = 1e-5 * eye(18);
            old_fn = @tetheredThreeBodyEkfPropagation;
            old_rhs = @(t, x) old_fn(t, x, eta, reference.rate, free, spring, noise);
            new_rhs = @(t, x) matchedRhs(t, x, eta, frame, reference, free, noise);
            old = ode113(old_rhs, [0, time], [state; P(:)], ...
                         odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
            new = ode113(new_rhs, [0, time], [state; P(:)], ...
                         odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
            tc.verifyEqual(new.y(:, end), old.y(:, end), 'AbsTol', 1e-10);
            prior = new.y(1:18, end);
            covariance = reshape(new.y(19:end, end), 18, 18);
            observation = old.y(1:18, end);
            model = @(x) identityMeasurement(x);
            [posterior, updated] = coa.filter.ekfUpdate(prior, covariance, ...
                                                        observation, model);
            tc.verifyEqual(posterior, observation, 'AbsTol', 1e-10);
            tc.verifyLessThan(trace(updated), trace(covariance));
        end

        function rejectsInvalidNoise(tc)
            % Check that it rejects invalid noise.
            [state, eta, frame, reference, free, noise] = inputs();
            P = eye(18);
            noise.common_acceleration_psd = -1;
            rhs = @coa.filter.propagate;

            tc.verifyError(@() rhs(0, [state; P(:)], eta, frame, reference, ...
                                   free, noise), ?MException);
            noise.common_acceleration_psd = 0;
            noise.tension_psd = -1;

            tc.verifyError(@() rhs(0, [state; P(:)], eta, frame, reference, ...
                                   free, noise), ?MException);
            noise.tension_psd = 0;
            state(4:6) = state(1:3);
            process_noise = @coa.filter.processNoise;

            tc.verifyError(@() process_noise(state, eta, noise), ...
                           'coa:filter:processNoise:Coincident');
        end

    end
end

function [state, eta, frame, reference, free, noise] = inputs()
    % Shared nondimensional fixtures for these tests.
    state = [0.45; 0.12; 0.16; 0.62; 0.20; 0.12; 0.8; -0.1; 0.06; ...
             0.02; 0.24; 0.01; 0.05; 0.18; -0.04; -0.03; 0.11; 0.02];
    eta = 0.31;
    frame = struct('separation', 1.3, 'separation_rate', 0.08, ...
                   'separation_accel', -0.03);
    reference = struct('length', 0.31, 'rate', -0.025, 'acceleration', 0.017, ...
                       'stiffness', 2.4, 'damping', 1.3);
    free = @(~, x) coa.orbit.cr3bp(x, 0.012150584);
    noise = struct('tension_psd', 1e-6, 'transverse_psd', 1e-8, ...
                   'body_3_acceleration_psd', 1e-8, ...
                   'common_acceleration_psd', 2e-7);
end

function derivative = matchedRhs(time, packed, eta, frame, reference, free, noise)
    % coa.filter.propagate with the reference length advanced in time, matching the
    % truth model.
    reference.length = reference.length + time * reference.rate;
    rhs = @coa.filter.propagate;
    derivative = rhs(time, packed, eta, frame, reference, free, noise);
end

function [measurement, jacobian, covariance] = identityMeasurement(state)
    % Direct measurement of the whole state with 1e-4 * I noise.
    measurement = state;
    jacobian = eye(18);
    covariance = 1e-4 * eye(18);
end
