% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        TetheredThreeBodyEkfPropagationStateTest < ...
        testInputs.TetheredReferenceParameters
    % Tests for the fixed-scale reference tetheredThreeBodyEkfPropagation: input
    % modes, output sizes and the state derivative.

    methods (Test)

        % (1) Input modes

        function rejectsPackedLengthOtherThanStateOrStateCovariance(tc)
            % The packed input must hold 18 (state) or 342 (state and covariance)
            % elements, so lengths 19 and 341 must raise an error.
            inputs = testInputs.tetheredEkfInputs();
            fn = inputs.accel_fn;
            noise = inputs.noise;

            tc.verifyError(@() tetheredEkf(0, zeros(19, 1), 0.3, 0.1, fn, noise), ...
                           'tetheredThreeBodyEkfPropagation:InvalidPackedState');
            tc.verifyError(@() tetheredEkf(0, zeros(341, 1), 0.3, 0.1, fn, noise), ...
                           'tetheredThreeBodyEkfPropagation:InvalidPackedState');
        end

        function covarianceModeRequiresEveryPsdField(tc)
            % Propagating covariance needs every process-noise PSD, so removing any one
            % of the tension, transverse or body-3 fields must raise an error.
            inputs = testInputs.tetheredEkfInputs();
            x = inputs.state;
            P = inputs.covariance;
            fn = inputs.accel_fn;
            noise = inputs.noise;

            for field = ["tension_psd", "transverse_psd", "body_3_acceleration_psd"]
                tc.verifyError(@() tetheredEkf(0, [x; P(:)], 0.3, 0.1, fn, ...
                                               rmfield(noise, field)), ...
                               'MATLAB:nonExistentField');
            end
        end

        function stateOnlyModeIgnoresProcessNoise(tc)
            % With an 18-element state no covariance is propagated, so a noise struct
            % lacking every PSD field must be ignored and change nothing.
            inputs = testInputs.tetheredEkfInputs();
            x = inputs.state;
            fn = inputs.accel_fn;
            without_noise = tetheredEkf(0, x, 0.3, 0.1, fn);
            with_bad_noise = tetheredEkf(0, x, 0.3, 0.1, fn, struct("unrelated", 1));

            tc.verifyEqual(with_bad_noise, without_noise);
        end

        % (2) Output sizes and mode consistency

        function outputSizes(tc, state, mass_2_fraction, tether_length_rate)
            % The derivative has the input's size: 18 for the state alone, 342 for the
            % state with its column-stacked 18x18 covariance.
            inputs = testInputs.tetheredEkfInputs();
            P = inputs.covariance;
            fn = inputs.accel_fn;
            noise = inputs.noise;
            d_state = tetheredEkf(0, state, mass_2_fraction, tether_length_rate, fn);
            d_packed = tetheredEkf(0, [state; P(:)], mass_2_fraction, ...
                                   tether_length_rate, fn, noise);
            tc.verifySize(d_state, [18, 1]);
            tc.verifySize(d_packed, [342, 1]);
        end

        function stateDerivativeIndependentOfMode(tc, state, mass_2_fraction, ...
                                                  tether_length_rate)
            % The first 18 rows of the packed derivative must equal the state-only
            % derivative, so propagating covariance cannot change the state dynamics.
            inputs = testInputs.tetheredEkfInputs();
            P = inputs.covariance;
            fn = inputs.accel_fn;
            noise = inputs.noise;
            d_state = tetheredEkf(0, state, mass_2_fraction, tether_length_rate, fn);
            d_packed = tetheredEkf(0, [state; P(:)], mass_2_fraction, ...
                                   tether_length_rate, fn, noise);
            tc.verifyEqual(d_packed(1:18), d_state);
        end

        function timeIndependentAccelerationIgnoresTime(tc, state)
            % With a constant reference length, nothing depends on time.
            inputs = testInputs.tetheredEkfInputs();
            P = inputs.covariance;
            fn = inputs.accel_fn;
            noise = inputs.noise;
            packed = [state; P(:)];
            d0 = tetheredEkf(0, packed, 0.3, 0, fn, noise);
            d1 = tetheredEkf(7.5, packed, 0.3, 0, fn, noise);

            tc.verifyEqual(d1, d0);
        end

        function timeDependentAccelerationUsesCurrentTimeAndJacobians(tc)
            % For an acceleration that changes with t, at two times: the mass-weighted
            % tether accelerations must sum to the free one, body 3 must follow fn(t),
            % and P_dot with P = I must equal F + F' from central differences at t.
            inputs = testInputs.tetheredEkfInputs();
            state = inputs.state;
            no_noise = inputs.no_noise;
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
            inputs = testInputs.tetheredEkfInputs();
            fn = inputs.accel_fn;
            rhs = @(t, y) tetheredEkf(t, y, 0.3, 0, fn);
            [~, y] = ode45(rhs, [0, 1e-3], state);

            tc.verifySize(y, [size(y, 1), 18]);
            tc.verifyTrue(all(isfinite(y), "all"));
        end

        function springDamperDerivativeMatchesTetherModel(tc, state)
            % The state rate must be the velocities, then coa.tether.springDamperAccel
            % for bodies 1 and 2 with the fixture spring, then accel_fn for body 3.
            inputs = testInputs.tetheredEkfInputs();
            fn = inputs.accel_fn;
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
            inputs = testInputs.tetheredEkfInputs();
            fn = inputs.accel_fn;
            no_noise = inputs.no_noise;
            packed = [state; reshape(eye(18), [], 1)];
            d = tetheredEkf(0.2, packed, 0.3, 0.05, fn, no_noise);
            actual = reshape(d(19:end), [18, 18]);

            state_rhs = @(x) tetheredEkf(0.2, x, 0.3, 0.05, fn);
            jacobian = centralDifferenceJacobian(state_rhs, state, "step", 1e-6);

            expected = jacobian + jacobian';

            tc.verifyEqual(actual, expected, ...
                           "AbsTol", 1e-5 * max(abs(expected(:))));
        end

        % (3) State derivative

        function stateDerivativeMatchesBodyModels(tc, state, mass_2_fraction, ...
                                                  tether_length_rate)
            % Over the swept states, mass splits and rates, the state rate must be the
            % velocities, the springDamperAccel pair, then accel_fn for body 3.
            inputs = testInputs.tetheredEkfInputs();
            fn = inputs.accel_fn;
            d = tetheredEkf(0, state, mass_2_fraction, tether_length_rate, fn);

            [x1, x2, x3] = bodyStates(state);
            spring = inputs.spring;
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
            inputs = testInputs.tetheredEkfInputs();
            fn = inputs.accel_fn;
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
    x1 = state(coa.util.bodyRows(1));
    x2 = state(coa.util.bodyRows(2));
    x3 = state(coa.util.bodyRows(3));
end

function [a, da_dp, da_dv] = timeDependentAccel(t, state)
    % Linear acceleration whose coefficients depend on t, with its exact Jacobians.
    a = (1 + t) * state(1:3) + (2 - t) * state(4:6);

    if nargout > 1
        da_dp = (1 + t) * eye(3);
        da_dv = (2 - t) * eye(3);
    end
end
