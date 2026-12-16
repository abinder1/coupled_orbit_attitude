% Copyright (c) 2026 Andrew Binder

classdef TetheredThreeBodyEkfPropagationStateTest < matlab.unittest.TestCase
    % Tests for the fixed-scale reference tetheredThreeBodyEkfPropagation: input
    % modes, output sizes and the state derivative.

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

        % (1) Input modes

        function rejectsPackedLengthOtherThanStateOrStateCovariance(tc)
            % Check that it rejects packed length other than state or state covariance.
            [~, ~, fn, noise] = tetheredEkfInputs();

            tc.verifyError(@() tetheredEkf(0, zeros(19, 1), 0.3, 0.1, fn, noise), ...
                           ?MException);
            tc.verifyError(@() tetheredEkf(0, zeros(341, 1), 0.3, 0.1, fn, noise), ...
                           ?MException);
        end

        function covarianceModeRequiresEveryPsdField(tc)
            % Check that covariance mode requires every PSD field.
            [x, P, fn, noise] = tetheredEkfInputs();

            for field = ["tension_psd", "transverse_psd", "body_3_acceleration_psd"]
                tc.verifyError(@() tetheredEkf(0, [x; P(:)], 0.3, 0.1, fn, ...
                                               rmfield(noise, field)), ?MException);
            end
        end

        function stateOnlyModeIgnoresProcessNoise(tc)
            % Check that state only mode ignores process noise.
            [x, ~, fn] = tetheredEkfInputs();
            without_noise = tetheredEkf(0, x, 0.3, 0.1, fn);
            with_bad_noise = tetheredEkf(0, x, 0.3, 0.1, fn, struct("unrelated", 1));

            tc.verifyEqual(with_bad_noise, without_noise);
        end

        % (2) Output sizes and mode consistency

        function outputSizes(tc, state, mass_2_fraction, tether_length_rate)
            % Check the output sizes.
            [~, P, fn, noise] = tetheredEkfInputs();
            d_state = tetheredEkf(0, state, mass_2_fraction, tether_length_rate, fn);
            d_packed = tetheredEkf(0, [state; P(:)], mass_2_fraction, ...
                                   tether_length_rate, fn, noise);
            tc.verifySize(d_state, [18, 1]);
            tc.verifySize(d_packed, [342, 1]);
        end

        function stateDerivativeIndependentOfMode(tc, state, mass_2_fraction, ...
                                                  tether_length_rate)
            % Check that the state derivative does not depend on the mode.
            [~, P, fn, noise] = tetheredEkfInputs();
            d_state = tetheredEkf(0, state, mass_2_fraction, tether_length_rate, fn);
            d_packed = tetheredEkf(0, [state; P(:)], mass_2_fraction, ...
                                   tether_length_rate, fn, noise);
            tc.verifyEqual(d_packed(1:18), d_state);
        end

        function timeIndependentAccelerationIgnoresTime(tc, state)
            % With a constant reference length, nothing depends on time.
            [~, P, fn, noise] = tetheredEkfInputs();
            packed = [state; P(:)];
            d0 = tetheredEkf(0, packed, 0.3, 0, fn, noise);
            d1 = tetheredEkf(7.5, packed, 0.3, 0, fn, noise);

            tc.verifyEqual(d1, d0);
        end

        function timeDependentAccelerationUsesCurrentTimeAndJacobians(tc)
            % Check that time dependent acceleration uses current time and Jacobians.
            [state, ~, ~, ~, no_noise] = tetheredEkfInputs();
            fn = @timeDependentAccel;
            eta = 0.3;
            [x1, x2, x3] = bodyStates(state);

            for t = [0.2, 0.7]
                d = tetheredEkf(t, state, eta, 0.05, fn);
                free = (1 - eta) * fn(t, x1) + eta * fn(t, x2);

                tc.verifyEqual((1 - eta) * d(10:12) + eta * d(13:15), ...
                               free, "AbsTol", 1e-12);
                tc.verifyEqual(d(16:18), fn(t, x3), "AbsTol", 1e-12);

                packed = [state; reshape(eye(18), [], 1)];
                packed_derivative = tetheredEkf(t, packed, eta, 0.05, fn, no_noise);
                state_rhs = @(x) tetheredEkf(t, x, eta, 0.05, fn);
                jacobian = centralDifferenceJacobian(state_rhs, state);

                tc.verifyEqual(reshape(packed_derivative(19:end), [18, 18]), ...
                               jacobian + jacobian', "AbsTol", 1e-8);
            end
        end

        function worksAsOdeFunction(tc, state)
            % The signature must be usable directly by the ODE suite.
            [~, ~, fn] = tetheredEkfInputs();
            rhs = @(t, y) tetheredEkf(t, y, 0.3, 0, fn);
            [~, y] = ode45(rhs, [0, 1e-3], state);

            tc.verifySize(y, [size(y, 1), 18]);
            tc.verifyTrue(all(isfinite(y), "all"));
        end

        function springDamperDerivativeMatchesTetherModel(tc, state)
            % Check that spring damper derivative matches tether model.
            [~, ~, fn] = tetheredEkfInputs();
            d = tetheredEkf(0.2, state, 0.3, 0.05, fn);

            [x1, x2, x3] = bodyStates(state);
            expected = coa.tether.springDamperAccel(0.2, x1, x2, 0.3, 0.1, ...
                                                    0.05, 3, 4, fn);
            tc.verifyEqual(d(1:9), state(10:18));
            tc.verifyEqual(d(10:15), expected);
            tc.verifyEqual(d(16:18), fn(0.2, x3));
        end

        function springDamperCovarianceUsesItsJacobian(tc, state)
            % With zero noise and P = I, P_dot = F + F', so the symmetric part
            % of the numerical Jacobian of the state derivative must match.
            [~, ~, fn, ~, no_noise] = tetheredEkfInputs();
            packed = [state; reshape(eye(18), [], 1)];
            d = tetheredEkf(0.2, packed, 0.3, 0.05, fn, no_noise);
            actual = reshape(d(19:end), [18, 18]);

            step = 1e-6;
            jacobian = zeros(18);

            for k = 1:18
                shift = zeros(18, 1);
                shift(k) = step;
                jacobian(:, k) = (tetheredEkf(0.2, state + shift, 0.3, 0.05, fn) - ...
                                  tetheredEkf(0.2, state - shift, 0.3, 0.05, fn)) / ...
                                 (2 * step);
            end

            expected = jacobian + jacobian';

            tc.verifyEqual(actual, expected, ...
                           "AbsTol", 1e-5 * max(abs(expected(:))));
        end

        % (3) State derivative

        function stateDerivativeMatchesBodyModels(tc, state, mass_2_fraction, ...
                                                  tether_length_rate)
            % Check that state derivative matches body models.
            [~, ~, fn] = tetheredEkfInputs();
            d = tetheredEkf(0, state, mass_2_fraction, tether_length_rate, fn);

            [x1, x2, x3] = bodyStates(state);
            [~, ~, ~, ~, ~, spring] = tetheredEkfInputs();
            tether_acceleration = ...
                coa.tether.springDamperAccel(0, x1, x2, mass_2_fraction, ...
                                             spring.initial_length, ...
                                             tether_length_rate, ...
                                             spring.stiffness, ...
                                             spring.damping, fn);

            tc.verifyEqual(d(1:9), state(10:18));
            tc.verifyEqual(d(10:15), tether_acceleration);
            tc.verifyEqual(d(16:18), fn(0, x3));
        end

        function body3IsDecoupledFromTether(tc, state)
            % Moving bodies 1 and 2 must not change body 3's derivative.
            [~, ~, fn] = tetheredEkfInputs();
            d = tetheredEkf(0, state, 0.3, 0.1, fn);
            moved = state;
            moved([1:6, 10:15]) = moved([1:6, 10:15]) + 0.05;
            d_moved = tetheredEkf(0, moved, 0.3, 0.1, fn);

            tc.verifyEqual(d_moved([7:9, 16:18]), d([7:9, 16:18]));
        end

    end
end

function [x1, x2, x3] = bodyStates(state)
    % Per-body [position; velocity] from the 18-element state.
    x1 = state([1:3, 10:12]);
    x2 = state([4:6, 13:15]);
    x3 = state([7:9, 16:18]);
end

function [a, da_dp, da_dv] = timeDependentAccel(t, state)
    % Linear acceleration whose coefficients depend on t, with its exact Jacobians.
    a = (1 + t) * state(1:3) + (2 - t) * state(4:6);

    if nargout > 1
        da_dp = (1 + t) * eye(3);
        da_dv = (2 - t) * eye(3);
    end
end
