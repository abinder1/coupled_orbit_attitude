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
            model = inputs.model;
            model.process_noise = inputs.noise;

            for packed_length = [19, 341]
                packed = zeros(packed_length, 1);
                propagate = @() tetheredThreeBodyEkfPropagation(0, packed, model);
                tc.verifyError(propagate, ...
                               'tetheredThreeBodyEkfPropagation:InvalidPackedState');
            end
        end

        function covarianceModeRequiresEveryPsdField(tc)
            % Propagating covariance needs every process-noise PSD, so removing any one
            % of the tension, transverse, body-3 or common fields must raise an error.
            inputs = testInputs.tetheredEkfInputs();
            x = inputs.state;
            P = inputs.covariance;
            model = inputs.model;

            fields = ["tension_psd", "transverse_psd", "body_3_acceleration_psd", ...
                      "common_acceleration_psd"];
            for field = fields
                model.process_noise = rmfield(inputs.noise, field);
                propagate = @() tetheredThreeBodyEkfPropagation(0, [x; P(:)], model);
                tc.verifyError(propagate, 'MATLAB:nonExistentField');
            end
        end

        function stateOnlyModeIgnoresProcessNoise(tc)
            % With an 18-element state no covariance is propagated, so a noise struct
            % lacking every PSD field must be ignored and change nothing.
            inputs = testInputs.tetheredEkfInputs();
            x = inputs.state;
            model = inputs.model;
            without_noise = tetheredThreeBodyEkfPropagation(0, x, model);
            model.process_noise = struct("unrelated", 1);
            with_bad_noise = tetheredThreeBodyEkfPropagation(0, x, model);

            tc.verifyEqual(with_bad_noise, without_noise);
        end

        % (2) Output sizes and mode consistency

        function outputSizes(tc, state, mass_2_fraction, tether_length_rate)
            % The derivative has the input's size: 18 for the state alone, 342 for the
            % state with its column-stacked 18x18 covariance.
            inputs = testInputs.tetheredEkfInputs();
            P = inputs.covariance;
            model = inputs.model;
            model.mass_2_fraction = mass_2_fraction;
            model.tether_length_rate = tether_length_rate;
            d_state = tetheredThreeBodyEkfPropagation(0, state, model);
            model.process_noise = inputs.noise;
            d_packed = tetheredThreeBodyEkfPropagation(0, [state; P(:)], model);
            tc.verifySize(d_state, [18, 1]);
            tc.verifySize(d_packed, [342, 1]);
        end

        function stateDerivativeIndependentOfMode(tc, state, mass_2_fraction, ...
                                                  tether_length_rate)
            % The first 18 rows of the packed derivative must equal the state-only
            % derivative, so propagating covariance cannot change the state dynamics.
            inputs = testInputs.tetheredEkfInputs();
            P = inputs.covariance;
            model = inputs.model;
            model.mass_2_fraction = mass_2_fraction;
            model.tether_length_rate = tether_length_rate;
            d_state = tetheredThreeBodyEkfPropagation(0, state, model);
            model.process_noise = inputs.noise;
            d_packed = tetheredThreeBodyEkfPropagation(0, [state; P(:)], model);
            tc.verifyEqual(d_packed(1:18), d_state);
        end

        function timeIndependentAccelerationIgnoresTime(tc, state)
            % With a constant reference length, nothing depends on time.
            inputs = testInputs.tetheredEkfInputs();
            P = inputs.covariance;
            model = inputs.model;
            model.tether_length_rate = 0;
            model.process_noise = inputs.noise;
            packed = [state; P(:)];
            d0 = tetheredThreeBodyEkfPropagation(0, packed, model);
            d1 = tetheredThreeBodyEkfPropagation(7.5, packed, model);

            tc.verifyEqual(d1, d0);
        end

        function timeDependentAccelerationUsesCurrentTimeAndJacobians(tc)
            % For an acceleration that changes with t, at two times: the mass-weighted
            % tether accelerations must sum to the free one, body 3 must follow fn(t),
            % and P_dot with P = I must equal F + F' from central differences at t.
            inputs = testInputs.tetheredEkfInputs();
            state = inputs.state;
            fn = @timeDependentAccel;
            model = inputs.model;
            eta = model.mass_2_fraction;
            model.tether_length_rate = 0.05;
            model.accel_fn = fn;
            model.process_noise = inputs.no_noise;
            [x1, x2, x3] = bodyStates(state);

            for t = [0.2, 0.7]
                d = tetheredThreeBodyEkfPropagation(t, state, model);
                free = (1 - eta) * fn(t, x1) + eta * fn(t, x2);

                tc.verifyEqual((1 - eta) * d(10:12) + eta * d(13:15), ...
                               free, "AbsTol", 1e-12);
                tc.verifyEqual(d(16:18), fn(t, x3), "AbsTol", 1e-12);

                packed = [state; reshape(eye(18), [], 1)];
                packed_derivative = tetheredThreeBodyEkfPropagation(t, packed, model);
                state_rhs = @(x) tetheredThreeBodyEkfPropagation(t, x, model);
                step = 1e-6;
                jacobian = centralDifferenceJacobian(state_rhs, state, "step", step);
                tolerance = centralDifferenceTolerance(state_rhs, state, "step", step);

                % F + F' adds two finite-difference errors.
                tc.verifyEqual(reshape(packed_derivative(19:end), [18, 18]), ...
                               jacobian + jacobian', "AbsTol", 2 * tolerance);
            end
        end

        function worksAsOdeFunction(tc, state)
            % The signature must be usable directly by the ODE suite.
            inputs = testInputs.tetheredEkfInputs();
            model = inputs.model;
            model.tether_length_rate = 0;
            rhs = @(t, y) tetheredThreeBodyEkfPropagation(t, y, model);
            [~, y] = ode45(rhs, [0, 1e-3], state);

            tc.verifySize(y, [size(y, 1), 18]);
            tc.verifyTrue(all(isfinite(y), "all"));
        end

        function springDamperDerivativeMatchesTetherModel(tc, state)
            % The state rate must be the velocities, then coa.tether.springDamperAccel
            % for bodies 1 and 2 with the fixture spring, then accel_fn for body 3.
            inputs = testInputs.tetheredEkfInputs();
            fn = inputs.accel_fn;
            model = inputs.model;
            model.tether_length_rate = 0.05;
            d = tetheredThreeBodyEkfPropagation(0.2, state, model);

            [x1, x2, x3] = bodyStates(state);
            spring = inputs.spring;
            reference = coa.tether.linearReference(0.2, spring.initial_length, 0.05, ...
                                                   spring.stiffness, spring.damping);
            expected = ...
                coa.tether.springDamperAccel(0.2, x1, x2, model.mass_2_fraction, ...
                                             reference, fn);
            tc.verifyEqual(d(1:9), state(10:18));
            tc.verifyEqual(d(10:15), expected);
            tc.verifyEqual(d(16:18), fn(0.2, x3));
        end

        function springDamperCovarianceUsesItsJacobian(tc, state)
            % With zero noise and P = I, P_dot = F + F', so the symmetric part
            % of the numerical Jacobian of the state derivative must match.
            inputs = testInputs.tetheredEkfInputs();
            model = inputs.model;
            model.tether_length_rate = 0.05;
            model.process_noise = inputs.no_noise;
            packed = [state; reshape(eye(18), [], 1)];
            d = tetheredThreeBodyEkfPropagation(0.2, packed, model);
            actual = reshape(d(19:end), [18, 18]);

            state_rhs = @(x) tetheredThreeBodyEkfPropagation(0.2, x, model);
            step = 1e-6;
            jacobian = centralDifferenceJacobian(state_rhs, state, "step", step);
            tolerance = centralDifferenceTolerance(state_rhs, state, "step", step);

            % F + F' adds two finite-difference errors.
            tc.verifyEqual(actual, jacobian + jacobian', "AbsTol", 2 * tolerance);
        end

        % (3) State derivative

        function stateDerivativeMatchesBodyModels(tc, state, mass_2_fraction, ...
                                                  tether_length_rate)
            % Over the swept states, mass splits and rates, the state rate must be the
            % velocities, the springDamperAccel pair, then accel_fn for body 3.
            inputs = testInputs.tetheredEkfInputs();
            fn = inputs.accel_fn;
            model = inputs.model;
            model.mass_2_fraction = mass_2_fraction;
            model.tether_length_rate = tether_length_rate;
            d = tetheredThreeBodyEkfPropagation(0, state, model);

            [x1, x2, x3] = bodyStates(state);
            spring = inputs.spring;
            reference = coa.tether.linearReference(0, spring.initial_length, ...
                                                   tether_length_rate, ...
                                                   spring.stiffness, spring.damping);
            tether_acceleration = ...
                coa.tether.springDamperAccel(0, x1, x2, mass_2_fraction, ...
                                             reference, fn);

            tc.verifyEqual(d(1:9), state(10:18));
            tc.verifyEqual(d(10:15), tether_acceleration);
            tc.verifyEqual(d(16:18), fn(0, x3));
        end

        function body3IsDecoupledFromTether(tc, state)
            % Moving bodies 1 and 2 must not change body 3's derivative.
            inputs = testInputs.tetheredEkfInputs();
            d = tetheredThreeBodyEkfPropagation(0, state, inputs.model);
            moved = state;
            moved([1:6, 10:15]) = moved([1:6, 10:15]) + 0.05;
            d_moved = tetheredThreeBodyEkfPropagation(0, moved, inputs.model);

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
