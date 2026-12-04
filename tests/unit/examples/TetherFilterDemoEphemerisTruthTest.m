% Copyright (c) 2026 Andrew Binder

classdef TetherFilterDemoEphemerisTruthTest < matlab.unittest.TestCase
    % Tests for the demo's time-dependent ephemeris truth dynamics.
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            addpath(fullfile(root, 'examples'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function zeroTetherForceMatchesPublicDerivative(tc)
            [parameters, config, state] = inputs();
            truth_rhs = @tetherFilterDemoSupport.ephemerisTruthDynamics;
            stiffness = 100;
            config.spring_damper.stiffness = stiffness;
            config.spring_damper.damping = 0;
            config.tether_length_rate = 0;

            for tau = [0, 0.12, 0.3]
                free = freeDerivatives(tau, state, parameters);
                separation = state(4:6) - state(1:3);
                relative_velocity = state(13:15) - state(10:12);
                distance = norm(separation);
                direction = separation / distance;
                length_rate = dot(direction, relative_velocity);
                natural_length_acceleration = ...
                    dot(direction, free(13:15) - free(10:12)) + ...
                    (dot(relative_velocity, relative_velocity) - length_rate^2) / ...
                    distance;
                config.spring_damper.initial_length = ...
                    distance + natural_length_acceleration / stiffness;

                actual = truth_rhs(tau, state, config, parameters);
                tc.verifyEqual(actual, free, 'AbsTol', 1e-11);
            end
        end

        function tetherForceCancelsAndPayloadIsFree(tc)
            [parameters, config, state] = inputs();
            truth_rhs = @tetherFilterDemoSupport.ephemerisTruthDynamics;
            eta = config.mass_2_fraction;

            for use_spring = [false, true]
                if ~use_spring
                    config.spring_damper = struct();
                else
                    config.spring_damper = struct('initial_length', 0.08, ...
                                                  'stiffness', 3, 'damping', 4);
                end
                for tau = [0, 0.12, 0.3]
                    free = freeDerivatives(tau, state, parameters);
                    actual = truth_rhs(tau, state, config, parameters);
                    correction_1 = actual(10:12) - free(10:12);
                    correction_2 = actual(13:15) - free(13:15);

                    tc.verifyEqual(actual(1:9), state(10:18), 'AbsTol', 0);
                    tc.verifyEqual(actual(16:18), free(16:18), 'AbsTol', 1e-12);
                    tc.verifyGreaterThan(norm(correction_1), 1e-8);
                    tc.verifyEqual((1 - eta) * correction_1 + eta * correction_2, ...
                                   zeros(3, 1), 'AbsTol', 1e-12);
                    tc.verifyEqual(cross(state(4:6) - state(1:3), correction_1), ...
                                   zeros(3, 1), 'AbsTol', 1e-12);
                end
            end
        end

        function payloadAccelerationAgreesInInertialAxes(tc)
            [parameters, config, state] = inputs();
            truth_rhs = @tetherFilterDemoSupport.ephemerisTruthDynamics;
            frame = @emframe.orbit.earthMoonFrameKinematics;
            inertial_rhs = @emframe.embInertialDerivative;
            for tau = [0, 0.12, 0.3]
                derivative = truth_rhs(tau, state, config, parameters);
                [basis, omega, omega_dot] = frame(parameters.ephemeris.moon(tau));
                position = state(7:9);
                velocity = state(16:18);
                inertial_state = [basis * position; ...
                                  basis * (velocity + cross(omega, position))];
                inertial_derivative = inertial_rhs(tau, inertial_state, parameters);
                transport = 2 * cross(omega, velocity) + ...
                            cross(omega_dot, position) + ...
                            cross(omega, cross(omega, position));
                inertial_acceleration = basis * (derivative(16:18) + transport);

                tc.verifyEqual(inertial_acceleration, inertial_derivative(4:6), ...
                               'AbsTol', 1e-11);
            end
        end

        function usesSolverTimeAndRejectsOutOfWindow(tc)
            [parameters, config, state] = inputs();
            truth_rhs = @tetherFilterDemoSupport.ephemerisTruthDynamics;
            first = truth_rhs(0, state, config, parameters);
            later = truth_rhs(0.3, state, config, parameters);
            tc.verifyGreaterThan(norm(later - first), 1e-8);

            rhs = @() truth_rhs(0.5, state, config, parameters);
            tc.verifyError(rhs, 'emframe:validation:PreparedOutOfCoverage');
        end

        function scenarioSelectsEphemerisOnlyForTruth(tc)
            import tetherFilterDemoSupport.*
            [parameters, config, state] = inputs();
            config.truth_model = "ephemeris";
            config.ephemeris_parameters = parameters;
            config.mu = 0.012150585;
            noise = struct('tension_psd', 1e-6, 'transverse_psd', 1e-8, ...
                           'body_3_acceleration_psd', 1e-8);
            truth_rhs = Scenario.truthDynamicsFunction(config);
            filter_rhs = Scenario.filterDynamicsFunction(config, noise);
            cr3bp_rhs = Scenario.cr3bpDynamicsFunction(config, noise);
            expected_truth = ephemerisTruthDynamics(0.12, state, config, parameters);
            packed = [state; zeros(324, 1)];

            tc.verifyEqual(truth_rhs(0.12, state), expected_truth, 'AbsTol', 0);
            tc.verifyEqual(filter_rhs(0.12, packed), cr3bp_rhs(0.12, packed), ...
                           'AbsTol', 0);
        end

        function defaultFrameSelectsPulsatingOnlyForEphemeris(tc)
            import tetherFilterDemoSupport.*
            config = scenarioConfig();
            tc.verifyTrue(Coordinates.isPulsating(config));
            config.truth_model = "cr3bp";
            tc.verifyFalse(Coordinates.isPulsating(config));
            config.truth_model = "ephemeris";
            config.ephemeris_frame = "fixed";
            tc.verifyFalse(Coordinates.isPulsating(config));
            config.ephemeris_frame = "invalid";
            tc.verifyError(@() Coordinates.isPulsating(config), ...
                           'tetherFilterDemoSupport:Coordinates:UnknownFrame');
        end

        function sharedScenarioRoutesPulsatingCoordinates(tc)
            import tetherFilterDemoSupport.*
            [~, config] = pulsatingScenarioInputs();
            config.ephemeris_frame = "pulsating";
            [state, covariance, factor] = Scenario.makeInitialEstimate(config);
            [expected, expected_covariance, expected_factor] = ...
                PulsatingScenario.makeInitialEstimate(config);
            tc.verifyEqual(state, expected, 'AbsTol', 0);
            tc.verifyEqual(covariance, expected_covariance, 'AbsTol', 0);
            tc.verifyEqual(factor, expected_factor, 'AbsTol', 0);
            tether = Scenario.initialTetherState(config);
            rendezvous = Scenario.rendezvousInitialState(tether, config);
            tc.verifyEqual(rendezvous, expected, 'AbsTol', 0);
            rhs = Scenario.truthDynamicsFunction(config);
            expected_rhs = PulsatingScenario.truthDynamicsFunction(config);
            tc.verifyEqual(rhs(0, state), expected_rhs(0, state), 'AbsTol', 0);
            payload = state([7:9, 16:18]);
            rhs = Scenario.singleBodyTruthFunction(config);
            expected_rhs = PulsatingScenario.singleBodyFunction(config);
            tc.verifyEqual(rhs(0, payload), expected_rhs(0, payload), 'AbsTol', 0);
            truth = Scenario.propagateScenario(state, config);
            direct = PulsatingScenario.propagateScenario(state, config);
            tc.verifyEqual(truth.truth_solution.y(:, end), ...
                           direct.truth_solution.y(:, end), 'AbsTol', 0);
        end

        function pulsatingAccelerationMatchesRotatingDerivative(tc)
            import tetherFilterDemoSupport.*
            import coa.frame.*
            import coa.orbit.ephemerisPulsatingAcceleration
            [parameters, ~, ~] = inputs();
            force = parameters.force;
            total_gm = force.earthGm + force.moonGm;
            pulsating = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            to_rotating = @pulsatingToRotatingState;
            to_pulsating_accel = @rotatingToPulsatingAcceleration;
            fixture = refinementPointwiseInputs();
            physical_force = emframe.makeForceModel(fixture.constants, ...
                                                    [10, 399, 301], true);
            unit_scales = struct('length', 1, 'time', 1);
            physical_parameters = emframe.prepareScaledDynamics(fixture.ephemeris, ...
                                                                [0, 172800], ...
                                                                physical_force, ...
                                                                unit_scales);

            for time = [0, 0.12, 0.3]
                relative = parameters.ephemeris.moon(time);
                [length, length_rate, length_accel, rate, rate_dot] = ...
                    pulsatingFrameScales(relative(:, 1:3), total_gm);
                rotating = to_rotating(pulsating, length, length_rate, rate);
                derivative = emframe.embRotatingDerivative(time, rotating, parameters);
                expected = to_pulsating_accel(derivative(4:6), pulsating, length, ...
                                              length_rate, length_accel, rate, ...
                                              rate_dot);
                actual = ephemerisPulsatingAcceleration(time, pulsating, parameters);
                physical_time = time * parameters.force.scales.time;
                physical = ephemerisPulsatingAcceleration(physical_time, pulsating, ...
                                                          physical_parameters);

                tc.verifyGreaterThan(abs(length_rate), 1e-8);
                tc.verifyGreaterThan(abs(rate_dot), 1e-8);
                tc.verifyEqual(actual, expected, 'RelTol', 1e-12, 'AbsTol', 1e-12);
                tc.verifyEqual(physical, actual, 'RelTol', 1e-12, 'AbsTol', 1e-12);
            end
        end

        function circularEphemerisAccelerationMatchesCr3bp(tc)
            import tetherFilterDemoSupport.*
            import coa.orbit.ephemerisPulsatingAcceleration
            fixture = refinementPointwiseInputs();
            force = emframe.makeForceModel(fixture.constants, ...
                                           [399, 301], false);
            total_gm = force.earthGm + force.moonGm;
            mu = force.moonGm / total_gm;
            radius = 384400;
            rate = sqrt(total_gm / radius^3);
            ephemeris = struct('moon', @(t) circularMoon(t, radius, rate), ...
                               'emb', @(~) zeros(3, 3), ...
                               'bodyState', @(id, t) circularBody(id, t, radius, ...
                                                                  rate, mu));
            parameters = struct('force', force, 'ephemeris', ephemeris);
            states = [0.6, 0.8; 0.1, -0.2; 0.12, 0.05; ...
                      0.02, -0.03; 0.24, 0.1; 0.01, -0.04];
            for time = [0, 50000, 100000]
                for k = 1:size(states, 2)
                    actual = ephemerisPulsatingAcceleration(time, states(:, k), ...
                                                            parameters);
                    expected = coa.orbit.cr3bp(states(:, k), mu);
                    tc.verifyEqual(actual, expected, 'RelTol', 1e-12, 'AbsTol', 1e-12);
                end
            end
        end

        function pulsatingTetherMatchesEphemerisTruth(tc)
            import tetherFilterDemoSupport.*
            import coa.frame.*
            import coa.orbit.ephemerisPulsatingAcceleration
            import coa.orbit.pulsatingTetherAccel
            [parameters, config, state] = inputs();
            config.tether_length_rate = 0.01;
            force = parameters.force;
            total_gm = force.earthGm + force.moonGm;
            to_pulsating = @rotatingToPulsatingState;
            to_rotating_accel = @pulsatingToRotatingAcceleration;
            free = @(time, x) ephemerisPulsatingAcceleration(time, x, parameters);
            for time = [0, 0.12, 0.3]
                relative = parameters.ephemeris.moon(time);
                [length, length_rate, length_accel, rate, rate_dot] = ...
                    pulsatingFrameScales(relative(:, 1:3), total_gm);
                frame = struct('separation', length, 'separation_rate', length_rate, ...
                               'separation_accel', length_accel, ...
                               'rate', rate, 'rate_dot', rate_dot);
                reference = struct('length', config.spring_damper.initial_length + ...
                                   time * config.tether_length_rate, ...
                                   'rate', config.tether_length_rate, ...
                                   'acceleration', 0, ...
                                   'stiffness', config.spring_damper.stiffness, ...
                                   'damping', config.spring_damper.damping);
                x1 = to_pulsating([state(1:3); state(10:12)], length, ...
                                  length_rate, rate);
                x2 = to_pulsating([state(4:6); state(13:15)], length, ...
                                  length_rate, rate);
                acceleration = pulsatingTetherAccel(time, x1, x2, ...
                                                    config.mass_2_fraction, ...
                                                    frame, reference, free);
                actual = [to_rotating_accel(acceleration(1:3), x1, length, ...
                                            length_rate, length_accel, ...
                                            rate, rate_dot); ...
                          to_rotating_accel(acceleration(4:6), x2, length, ...
                                            length_rate, length_accel, rate, rate_dot)];
                truth = ephemerisTruthDynamics(time, state, config, parameters);
                tc.verifyEqual(actual, truth(10:15), 'AbsTol', 1e-10);
            end
        end

        function comparesAccelerationsAtTruthStates(tc)
            import tetherFilterDemoSupport.*
            [parameters, config, state] = inputs();
            config.truth_model = "ephemeris";
            config.ephemeris_parameters = parameters;
            config.mu = 0.4;
            config.length_scale = 384400;
            config.time_scale = 375190.258892627;
            times = [0, 0.12, 0.3];
            states = [state, state + (1:18)' * 1e-4, state - (1:18)' * 1e-4];
            result = compareAccelerations(config, times, states);
            scale = 1000 * config.length_scale / config.time_scale^2;
            eta = config.mass_2_fraction;
            force = parameters.force;
            total_gm = force.earthGm + force.moonGm;
            mu = force.moonGm / total_gm;

            tc.verifySize(result.ephemeris_free, [3, 5, 3]);
            tc.verifySize(result.cr3bp_free, [3, 5, 3]);
            tc.verifyEqual(result.time_seconds, times * config.time_scale);
            tc.verifyEqual(result.mu, mu);
            for k = 1:numel(times)
                x = states(:, k);
                relative = parameters.ephemeris.moon(times(k));
                [basis, omega] = emframe.orbit.earthMoonFrameKinematics(relative);
                separation = norm(relative(:, 1));
                separation_rate = dot(relative(:, 1), relative(:, 2)) / separation;
                separation_accel = (dot(relative(:, 2), relative(:, 2)) + ...
                                    dot(relative(:, 1), relative(:, 3)) - ...
                                    separation_rate^2) / separation;
                rate = sqrt(total_gm / separation^3);
                rate_dot = -1.5 * rate * separation_rate / separation;
                tc.verifyEqual(result.kepler_rate(k), rate / config.time_scale);
                for body = 1:3
                    rows = 3 * (body - 1) + (1:3);
                    body_state = [x(rows); x(rows + 9)];
                    free = emframe.embRotatingDerivative(times(k), body_state, ...
                                                         parameters);
                    tc.verifyEqual(result.ephemeris_free(:, body, k), ...
                                   free(4:6) * scale, 'AbsTol', 1e-15);
                    inertial = [basis * body_state(1:3); ...
                                basis * (body_state(4:6) + ...
                                         cross(omega, body_state(1:3)))];
                    pulsating = ...
                        emframe.orbit.embInertialToPulsating(inertial, relative);
                    rho = pulsating(1:3);
                    rho_dot = pulsating(4:6);
                    rho_prime = rho_dot / rate;
                    rho_accel = rate^2 * coa.orbit.cr3bp([rho; rho_prime], mu) + ...
                                rate_dot * rho_prime;
                    step = 1e-3;
                    rho_plus = rho + step * rho_dot + step^2 / 2 * rho_accel;
                    rho_minus = rho - step * rho_dot + step^2 / 2 * rho_accel;
                    length_plus = separation + step * separation_rate + ...
                                  step^2 / 2 * separation_accel;
                    length_minus = separation - step * separation_rate + ...
                                   step^2 / 2 * separation_accel;
                    finite_difference = (length_plus * rho_plus - ...
                                         2 * separation * rho + ...
                                         length_minus * rho_minus) / step^2;
                    tc.verifyEqual(result.cr3bp_free(:, body, k), ...
                                   finite_difference * scale, 'AbsTol', 1e-9);
                end
                for field = ["ephemeris_free", "cr3bp_free"]
                    acceleration = result.(field);
                    tc.verifyEqual(acceleration(:, 4, k), ...
                                   (1 - eta) * acceleration(:, 1, k) + ...
                                   eta * acceleration(:, 2, k), 'AbsTol', 1e-15);
                    tc.verifyEqual(acceleration(:, 5, k), ...
                                   acceleration(:, 2, k) - acceleration(:, 1, k), ...
                                   'AbsTol', 1e-15);
                end
            end
            tc.verifyError(@() compareAccelerations(config, times, states(:, 1:2)), ...
                           'tetherFilterDemoSupport:compareAccelerations:SampleCount');
            config.truth_model = "cr3bp";
            tc.verifyError(@() compareAccelerations(config, times, states), ...
                           'tetherFilterDemoSupport:compareAccelerations:TruthModel');
        end

        function rendezvousUsesAbsoluteEphemerisTime(tc)
            import tetherFilterDemoSupport.*
            [parameters, config, state] = inputs();
            config.truth_model = "ephemeris";
            config.ephemeris_parameters = parameters;
            config.duration = 0.03;
            tether_state = state([1:6, 10:15]);
            initial = Scenario.rendezvousInitialState(tether_state, config);
            truth_rhs = Scenario.truthDynamicsFunction(config);
            truth = ode113(truth_rhs, [0, config.duration], initial, ...
                           odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
            final = truth.y(:, end);

            tc.verifyEqual(initial([1:6, 10:15]), tether_state, 'AbsTol', 0);
            tc.verifyEqual(final(7:9), final(4:6), 'AbsTol', 1e-8);
            tc.verifyEqual(final(16:18), final(13:15), 'AbsTol', 1e-8);
        end

        function pulsatingTruthMatchesRotatingTrajectoryAndRendezvous(tc)
            import tetherFilterDemoSupport.*
            [parameters, config] = pulsatingScenarioInputs();
            for tether_rate = [0, -0.001]
                config.tether_length_rate = tether_rate;
                initial = PulsatingScenario.makeInitialState(config);
                rotating_tether = Scenario.initialTetherState(config);
                rotating_initial = Scenario.rendezvousInitialState(rotating_tether, ...
                                                                   config);
                mapped_initial = pulsatingToRotating(initial, 0, parameters);
                tc.verifyEqual(mapped_initial, rotating_initial, 'AbsTol', 1e-9);

                pulsating = PulsatingScenario.propagateScenario(initial, config);
                rotating = Scenario.propagateScenario(mapped_initial, config);
                times = linspace(0, config.duration, 9);
                pulsating_states = deval(pulsating.truth_solution, times);
                rotating_states = deval(rotating.truth_solution, times);
                for k = 1:numel(times)
                    mapped = pulsatingToRotating(pulsating_states(:, k), times(k), ...
                                                 parameters);
                    tc.verifyEqual(mapped, rotating_states(:, k), 'AbsTol', 1e-9);
                end
                final = pulsating_states(:, end);
                tc.verifyEqual(final(7:9), final(4:6), 'AbsTol', 1e-9);
                tc.verifyEqual(final(16:18), final(13:15), 'AbsTol', 1e-9);
            end
        end

        function pulsatingInitializationPreservesPhysicalSpinAndRate(tc)
            import tetherFilterDemoSupport.*
            [parameters, config] = pulsatingScenarioInputs();
            config.tether_length_rate = -0.001;
            initial = PulsatingScenario.makeInitialState(config);
            frame = PulsatingScenario.frameScales(0, parameters);
            d = initial(4:6) - initial(1:3);
            w = initial(13:15) - initial(10:12);
            separation = frame.separation * d;
            relative_velocity = frame.separation_rate * d + ...
                                frame.separation * frame.rate * w;
            [basis, omega] = ...
                emframe.orbit.earthMoonFrameKinematics(parameters.ephemeris.moon(0));
            inertial_velocity = basis * (relative_velocity + cross(omega, separation));
            spin = [0; 0; config.spin_rate * config.time_scale];
            radial_velocity = config.tether_length_rate * separation / norm(separation);
            expected = basis * (cross(spin, separation) + radial_velocity);
            tc.verifyEqual(norm(separation) * config.length_scale, ...
                           config.tether_length_km, 'AbsTol', 1e-9);
            tc.verifyEqual(dot(separation, relative_velocity) / norm(separation), ...
                           config.tether_length_rate, 'AbsTol', 1e-12);
            tc.verifyEqual(inertial_velocity, expected, 'AbsTol', 1e-12);
        end

        function pulsatingTruthUsesTimeAndKeepsPayloadIndependent(tc)
            import tetherFilterDemoSupport.*
            [parameters, config] = pulsatingScenarioInputs();
            initial = PulsatingScenario.makeInitialState(config);
            rhs = PulsatingScenario.truthDynamicsFunction(config);
            first = rhs(0, initial);
            later = rhs(config.duration, initial);
            changed = initial;
            changed([7:9, 16:18]) = changed([7:9, 16:18]) + 0.02;
            changed_derivative = rhs(config.duration, changed);
            tc.verifyGreaterThan(norm(later - first), 1e-8);
            tc.verifyEqual(changed_derivative([1:6, 10:15]), ...
                           later([1:6, 10:15]), 'AbsTol', 0);
            single_rhs = PulsatingScenario.singleBodyFunction(config);
            tc.verifyEqual(later([7:9, 16:18]), ...
                           single_rhs(config.duration, initial([7:9, 16:18])), ...
                           'AbsTol', 0);
            tc.verifyError(@() rhs(0.5, initial), ...
                           'emframe:validation:PreparedOutOfCoverage');
            config.duration = 0.5;
            tc.verifyError(@() PulsatingScenario.makeInitialState(config), ...
                           'emframe:validation:PreparedOutOfCoverage');
            config.truth_model = "cr3bp";
            tc.verifyError(@() PulsatingScenario.truthDynamicsFunction(config), ...
                           'tetherFilterDemoSupport:PulsatingScenario:TruthModel');
            config.truth_model = "ephemeris";
            config.spring_damper = struct();
            id = 'tetherFilterDemoSupport:PulsatingScenario:SpringDamperRequired';
            tc.verifyError(@() PulsatingScenario.truthDynamicsFunction(config), id);
        end

        function pulsatingEstimateAndFilterUseScaledFrame(tc)
            import tetherFilterDemoSupport.*
            [parameters, config] = pulsatingScenarioInputs();
            [state, covariance, factor] = PulsatingScenario.makeInitialEstimate(config);
            [rotating_covariance, rotating_factor] = Scenario.initialCovariance(config);
            frame = PulsatingScenario.frameScales(0, parameters);
            jacobian = @coa.frame.pulsatingThreeBodyJacobian;
            J = jacobian(frame.separation, frame.separation_rate, frame.rate);
            tc.verifyEqual(J * covariance * J', rotating_covariance, 'AbsTol', 1e-14);
            tc.verifyEqual(J * factor, rotating_factor, 'AbsTol', 1e-14);
            tc.verifyEqual(covariance, factor * factor', 'AbsTol', 1e-14);
            tc.verifyGreaterThan(norm(covariance(1:9, 10:18), 'fro'), 1e-15);

            config.mu = 0.4;
            noise = PulsatingScenario.calibratedProcessNoise(config);
            rhs = PulsatingScenario.filterDynamicsFunction(config, noise);
            time = config.duration / 2;
            derivative = rhs(time, [state; covariance(:)]);
            frame = PulsatingScenario.frameScales(time, parameters);
            force = parameters.force;
            mu = force.moonGm / (force.earthGm + force.moonGm);
            payload = state([7:9, 16:18]);
            expected = frame.rate * coa.orbit.cr3bp(payload, mu);
            tc.verifyEqual(derivative(16:18), expected, 'AbsTol', 1e-12);
            tc.verifyTrue(all(isfinite(derivative)));
        end

        function pulsatingMeasurementUpdateAndStatisticsAreFrameInvariant(tc)
            import tetherFilterDemoSupport.*
            [parameters, config, rotating_truth] = inputs();
            config.truth_model = "ephemeris";
            config.ephemeris_frame = "pulsating";
            config.ephemeris_parameters = parameters;
            config.measurement_mask = 255;
            config.ekf_iterations = 1;
            time = 0.12;
            J = Coordinates.reportingJacobian(time, config);
            rotating_prior = rotating_truth + (1:18)' * 1e-5;
            A = eye(18) + 0.01 * reshape(sin(1:324), 18, 18);
            rotating_P = 1e-5 * (A * A');
            covariances = coa.meas.measurementCovariances(1, 1);
            initial_rng = rng;
            tc.addTeardown(@rng, initial_rng);
            rng(12);
            update = Filter.measurementUpdate(J \ rotating_prior, ...
                                              (J \ rotating_P) / J', ...
                                              J \ rotating_truth, ...
                                              covariances, config, time);
            fixed_config = config;
            fixed_config.ephemeris_frame = "fixed";
            rng(12);
            fixed = Filter.measurementUpdate(rotating_prior, rotating_P, ...
                                             rotating_truth, covariances, ...
                                             fixed_config, time);
            reported = Coordinates.reportingUpdate(update, time, config);
            tc.verifyEqual(reported.posterior_state, fixed.posterior_state, ...
                           'AbsTol', 1e-9);
            tc.verifyEqual(reported.posterior_covariance, ...
                           fixed.posterior_covariance, ...
                           'AbsTol', 1e-11);
            tc.verifyEqual(reported.gain, fixed.gain, 'AbsTol', 1e-8);
            tc.verifyEqual(update.innovation, fixed.innovation, 'AbsTol', 1e-12);
            tc.verifyEqual(update.innovation_covariance, ...
                           fixed.innovation_covariance, ...
                           'AbsTol', 1e-12);
            puls_error = update.truth_state - update.posterior_state;
            rot_error = reported.truth_state - reported.posterior_state;
            puls_nees = puls_error' * (update.posterior_covariance \ puls_error);
            rot_nees = rot_error' * (reported.posterior_covariance \ rot_error);
            tc.verifyEqual(puls_nees, rot_nees, 'RelTol', 1e-7);
            for body = 1:3
                rows = (3 * body - 2):(3 * body);
                rows = [rows, rows + 9];
                a = puls_error(rows)' * ...
                    (update.posterior_covariance(rows, rows) \ puls_error(rows));
                b = rot_error(rows)' * ...
                    (reported.posterior_covariance(rows, rows) \ rot_error(rows));
                tc.verifyEqual(a, b, 'RelTol', 1e-7);
            end
        end

        function reportingUsesCompleteTimeDependentCovariance(tc)
            import tetherFilterDemoSupport.*
            [parameters, config, state] = inputs();
            config.truth_model = "ephemeris";
            config.ephemeris_frame = "pulsating";
            config.ephemeris_parameters = parameters;
            config.position_rows = 1:9;
            config.velocity_rows = 10:18;
            config.length_scale = 384400;
            config.time_scale = 375190.258892627;
            times = [0, 0.12];
            A = eye(18) + reshape(sin(1:324), 18, 18) / 10;
            P = A * A';
            error = (1:18)' / 100;
            packed = repmat([state + error; P(:)], 1, 2);
            truth = repmat(state, 1, 2);
            history = Filter.appendPredictionHistory(Filter.emptyHistory(), times, ...
                                                     packed, truth, config);
            rotating = Coordinates.reportingStates(times, truth, config);
            for k = 1:2
                J = Coordinates.reportingJacobian(times(k), config);
                rot_error = J * error;
                rot_P = J * P * J';
                tc.verifyEqual(rotating(:, k), J * state, 'AbsTol', 1e-14);
                tc.verifyEqual(history.position_error(:, k), ...
                               rot_error(1:9) * config.length_scale, 'AbsTol', 1e-8);
                scale = config.length_scale / config.time_scale * 1000;
                tc.verifyEqual(history.velocity_error(:, k), ...
                               rot_error(10:18) * scale, 'AbsTol', 1e-10);
                tc.verifyEqual(history.velocity_sigma(:, k), ...
                               sqrt(diag(rot_P(10:18, 10:18))) * scale, ...
                               'AbsTol', 1e-10);
                simple_P = (J(10, 10)^2) * P(10:18, 10:18);
                tc.verifyGreaterThan(norm(rot_P(10:18, 10:18) - simple_P, 'fro'), ...
                                     1e-8);
            end
            invalid = @() Coordinates.reportingStates(times, truth(:, 1), config);
            tc.verifyError(invalid, 'tetherFilterDemoSupport:Coordinates:SampleCount');
        end

        function pulsatingFilterAndMonteCarloRunEndToEnd(tc)
            import tetherFilterDemoSupport.*
            [~, config] = pulsatingScenarioInputs();
            config.ephemeris_frame = "pulsating";
            config.process_noise = PulsatingScenario.calibratedProcessNoise(config);
            config.measurement_mask = 2^7 + 2^4;
            config.ekf_iterations = 1;
            config.measurement_count = 2;
            config.measurement_times = [0.001, 0.002];
            config.plot_samples_per_interval = 3;
            config.position_rows = 1:9;
            config.velocity_rows = 10:18;
            config.monte_carlo_runs = 2;
            config.nees_confidence = 0.95;
            initial_rng = rng;
            tc.addTeardown(@rng, initial_rng);
            rng(11);
            [state, covariance, factor] = PulsatingScenario.makeInitialEstimate(config);
            scenario = PulsatingScenario.propagateScenario(state, config);
            run = Filter.runFilter(scenario, state, covariance, config);
            monte_carlo = @MonteCarlo.runMonteCarlo;
            result = monte_carlo(scenario, state, covariance, factor, run, config);
            tc.verifySize(result.errors, [2, 2, 18]);
            tc.verifyTrue(all(isfinite(result.nees), 'all'));
            tc.verifyFalse(isfield(result, 'nis'));
            tc.verifyFalse(isfield(result, 'anis'));
            for k = 1:config.measurement_count
                time = config.measurement_times(k);
                J = Coordinates.reportingJacobian(time, config);
                expected_truth = J * deval(scenario.truth_solution, time);
                tc.verifyEqual(run.updates(k).truth_state, expected_truth, ...
                               'AbsTol', 1e-12);
            end
            config.truth_model = "cr3bp";
            tc.verifyFalse(Coordinates.isPulsating(config));
        end

        function fixedAndCr3bpFiltersRemainAvailable(tc)
            import tetherFilterDemoSupport.*
            [~, config] = pulsatingScenarioInputs();
            config.mu = 0.012150585;
            config.process_noise = struct('tension_psd', 1e-6, ...
                                          'transverse_psd', 1e-8, ...
                                          'body_3_acceleration_psd', 1e-8);
            config.measurement_mask = 2^7 + 2^4;
            config.ekf_iterations = 1;
            config.measurement_count = 2;
            config.measurement_times = [0.001, 0.002];
            config.plot_samples_per_interval = 3;
            config.position_rows = 1:9;
            config.velocity_rows = 10:18;
            config.monte_carlo_runs = 2;
            config.nees_confidence = 0.95;
            initial_rng = rng;
            tc.addTeardown(@rng, initial_rng);
            for truth_model = ["ephemeris", "cr3bp"]
                config.truth_model = truth_model;
                if truth_model == "ephemeris"
                    config.ephemeris_frame = "fixed";
                else
                    config.ephemeris_frame = "pulsating";
                    config = rmfield(config, 'ephemeris_parameters');
                end
                rng(13);
                [state, covariance, factor] = Scenario.makeInitialEstimate(config);
                scenario = Scenario.propagateScenario(state, config);
                run = Filter.runFilter(scenario, state, covariance, config);
                monte_carlo = @MonteCarlo.runMonteCarlo;
                result = monte_carlo(scenario, state, covariance, factor, run, config);
                tc.verifyTrue(all(isfinite(result.nees), 'all'));
                tc.verifyFalse(isfield(result, 'nis'));
                tc.verifyFalse(isfield(result, 'anis'));
                expected = deval(scenario.truth_solution, config.measurement_times(1));
                tc.verifyEqual(run.updates(1).truth_state, expected, 'AbsTol', 0);
            end
        end

        function pairedComparisonSharesPhysicalInitialConditions(tc)
            import tetherFilterDemoSupport.*
            [~, config] = pulsatingScenarioInputs();
            config.ephemeris_frame = "pulsating";
            config.duration_s = config.duration * config.time_scale;
            config.measurement_mask = 2^7 + 2^4;
            config.ekf_iterations = 1;
            config.measurement_count = 2;
            config.measurement_times = [0.001, 0.002];
            config.plot_samples_per_interval = 3;
            config.position_rows = 1:9;
            config.velocity_rows = 10:18;
            config.monte_carlo_runs = 2;
            config.nees_confidence = 0.95;
            before = rng;
            result = compareFilters(config, 27);
            tc.verifyEqual(rng, before);
            J = Coordinates.reportingJacobian(0, config);
            puls = result.cases(1);
            fixed = result.cases(2);
            control = result.cases(3);
            tc.verifyEqual(J * puls.initial_state, fixed.initial_state, ...
                           'AbsTol', 1e-12);
            tc.verifyEqual(J * puls.initial_factor, fixed.initial_factor, ...
                           'AbsTol', 1e-12);
            delta = result.initial_frame_rate - [0; 0; 1];
            for body = 1:3
                rows = (3 * body - 2):(3 * body);
                expected_velocity = fixed.initial_state(rows + 9) + ...
                                    cross(delta, fixed.initial_state(rows));
                tc.verifyEqual(control.initial_state(rows), ...
                               fixed.initial_state(rows), ...
                               'AbsTol', 1e-12);
                tc.verifyEqual(control.initial_state(rows + 9), expected_velocity, ...
                               'AbsTol', 1e-12);
                for column = 1:18
                    expected_factor = fixed.initial_factor(rows + 9, column) + ...
                                      cross(delta, fixed.initial_factor(rows, column));
                    tc.verifyEqual(control.initial_factor(rows + 9, column), ...
                                   expected_factor, 'AbsTol', 1e-12);
                end
            end
            for k = 1:2
                a = puls.result.reference_updates(k).truth_state;
                b = fixed.result.reference_updates(k).truth_state;
                tc.verifyEqual(a, b, 'AbsTol', 1e-8);
            end
            for k = 1:3
                tc.verifySize(result.cases(k).result.nees, [2, 2, 4]);
                tc.verifyTrue(all(isfinite(result.cases(k).result.nees), 'all'));
            end
        end

        function rejectsIncompleteRendezvousAndTruthPropagation(tc)
            import tetherFilterDemoSupport.*
            warning_id = 'MATLAB:ode113:IntegrationTolNotMet';
            fixture = matlab.unittest.fixtures.SuppressedWarningsFixture(warning_id);
            tc.applyFixture(fixture);
            failing_rhs = @(t, x) ones(size(x)) ./ (0.01 - t)^2;
            zero_rhs = @(~, x) zeros(size(x));
            tether = zeros(12, 1);
            id = 'tetherFilterDemoSupport:Scenario:TetherIncomplete';
            tc.verifyError(@() Scenario.rendezvousState(tether, 0.02, failing_rhs, ...
                                                        zero_rhs), id);
            id = 'tetherFilterDemoSupport:Scenario:PayloadIncomplete';
            tc.verifyError(@() Scenario.rendezvousState(tether, 0.02, zero_rhs, ...
                                                        failing_rhs), id);
            id = 'tetherFilterDemoSupport:Scenario:IncompleteTruthPropagation';
            tc.verifyError(@() Scenario.propagateTruth(zeros(18, 1), 0.02, ...
                                                       failing_rhs), id);
            id = 'tetherFilterDemoSupport:Filter:IncompletePropagation';
            propagate = @() Filter.propagate(failing_rhs, [0, 0.02], zeros(18, 1), ...
                                             odeset('RelTol', 1e-10));
            tc.verifyError(propagate, id);
        end

        function cr3bpRendezvousMatchesPreviousTimeConvention(tc)
            import tetherFilterDemoSupport.*
            [~, config, state] = inputs();
            config.truth_model = "cr3bp";
            config.mu = 0.012150585;
            config.duration = 0.03;
            tether_state = state([1:6, 10:15]);
            initial = Scenario.rendezvousInitialState(tether_state, config);
            truth_rhs = Scenario.truthDynamicsFunction(config);
            truth = ode113(truth_rhs, [0, config.duration], initial, ...
                           odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
            final = truth.y(:, end);
            catch_state = [final(4:6); final(13:15)];
            old_rhs = @(~, x) [x(4:6); coa.orbit.cr3bp(x, config.mu)];
            old_solution = ode113(old_rhs, [0, -config.duration], catch_state, ...
                                  odeset('AbsTol', 1e-10, 'RelTol', 1e-10));

            tc.verifyEqual(initial([7:9, 16:18]), old_solution.y(:, end), ...
                           'AbsTol', 1e-9);
        end

        function preparesScaledDefaultForceFromDeConstants(tc)
            import tetherFilterDemoSupport.*
            fixture = refinementPointwiseInputs();
            data = addDeConstants(fixture);
            config = struct('ephemeris_start_et', 0, 'duration_s', 86400, ...
                            'length_scale', 384400, 'time_scale', 375190.258892627);
            parameters = Ephemeris.prepareParameters(config, data);
            force = emframe.makeForceModel(fixture.constants);
            scales = struct('length', config.length_scale, 'time', config.time_scale);
            reference = emframe.prepareScaledDynamics(data, [0, 86400], force, scales);
            tau = 0.1;
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            actual = emframe.embRotatingDerivative(tau, state, parameters);
            expected = emframe.embRotatingDerivative(tau, state, reference);

            tc.verifyEqual(actual, expected, 'RelTol', 1e-12, 'AbsTol', 1e-12);
            tc.verifyError(@() parameters.ephemeris.moon(-0.01), ...
                           'emframe:validation:PreparedOutOfCoverage');
            tc.verifyError(@() parameters.ephemeris.moon(86400 / config.time_scale + ...
                                                         1e-6), ...
                           'emframe:validation:PreparedOutOfCoverage');

            data.constantNames = data.constantNames(2:end);
            data.constantValues = data.constantValues(2:end);
            tc.verifyError(@() Ephemeris.prepareParameters(config, data), ...
                           'emframe:validation:MissingDeConstant');
        end

        function preparedWindowCoversRoundedDuration(tc)
            % At this start, start + duration_s - start rounds below duration_s.
            import tetherFilterDemoSupport.*
            data = addDeConstants(refinementPointwiseInputs());
            config = struct('ephemeris_start_et', 43200.1, 'duration_s', 3600.1, ...
                            'length_scale', 384400, 'time_scale', 375190.258892627);
            start = config.ephemeris_start_et;
            tc.assertLessThan((start + config.duration_s) - start, config.duration_s);
            parameters = Ephemeris.prepareParameters(config, data);
            final_time = config.duration_s / config.time_scale;
            tc.verifyWarningFree(@() parameters.ephemeris.moon(final_time));
        end

        function initialTetherSpinUsesActualFrameRate(tc)
            import tetherFilterDemoSupport.*
            [parameters, config, ~] = inputs();
            config.truth_model = "ephemeris";
            config.ephemeris_parameters = parameters;
            config.length_scale = 384400;
            config.time_scale = 375190.258892627;
            config.tether_length_km = 200;
            config.spin_rate = 2 * pi / (55 * 60);
            config.tether_direction = [1; 2; 3] / sqrt(14);
            config.tether_length_rate = 0.001;
            config.halo_state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            config.duration = 0.003;
            config.initial_sigma = struct('com_position', 100, 'com_velocity', 1, ...
                                          'relative_position', 0.01, ...
                                          'relative_velocity', 0.1, ...
                                          'payload_position', 100, ...
                                          'payload_velocity', 1);
            initial = Scenario.makeInitialEstimate(config);
            [~, frame_rate] = ...
                emframe.orbit.earthMoonFrameKinematics(parameters.ephemeris.moon(0));
            separation = initial(4:6) - initial(1:3);
            rotating_relative_velocity = initial(13:15) - initial(10:12);
            inertial_relative_velocity = rotating_relative_velocity + ...
                                         cross(frame_rate, separation);
            spin = [0; 0; config.spin_rate * config.time_scale];
            expected = cross(spin, separation) + ...
                       config.tether_length_rate * separation / norm(separation);
            eta = config.mass_2_fraction;

            tc.verifyEqual(inertial_relative_velocity, expected, 'AbsTol', 1e-12);
            tc.verifyEqual((1 - eta) * initial(1:3) + eta * initial(4:6), ...
                           config.halo_state(1:3), 'AbsTol', 1e-14);
            tc.verifyEqual((1 - eta) * initial(10:12) + eta * initial(13:15), ...
                           config.halo_state(4:6), 'AbsTol', 1e-14);
            tc.verifyGreaterThan(abs(frame_rate(1)), 1e-8);

            config.truth_model = "cr3bp";
            config.mu = 0.012150585;
            initial = Scenario.makeInitialEstimate(config);
            initializer = @coa.orbit.tetherInitialState;
            legacy = initializer(config.halo_state, ...
                                 config.tether_length_km / config.length_scale, ...
                                 eta, config.spin_rate * config.time_scale, ...
                                 config.tether_length_rate, config.tether_direction);
            tc.verifyEqual(initial([1:6, 10:15]), legacy, 'AbsTol', 0);
        end

        function rejectsMissingOrInvalidLocalConfig(tc)
            import tetherFilterDemoSupport.*
            clearDe440Environment(tc);
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            config_path = fullfile(folder.Folder, 'config.json');
            tc.verifyError(@() Ephemeris.loadParameters(struct(), config_path), ...
                           'tetherFilterDemoSupport:Ephemeris:MissingConfig');
            setenv('EMFRAME_DE440_HEADER', 'header');
            tc.verifyError(@() Ephemeris.loadParameters(struct(), config_path), ...
                           'tetherFilterDemoSupport:Ephemeris:MissingConfig');
            setenv('EMFRAME_DE440_HEADER', '');
            writelines("{}", config_path);
            tc.verifyError(@() Ephemeris.loadParameters(struct(), config_path), ...
                           'tetherFilterDemoSupport:Ephemeris:InvalidConfig');
            writelines('{"EMFRAME_DE440_HEADER":"","EMFRAME_DE440_ASCII":"x"}', ...
                       config_path);
            tc.verifyError(@() Ephemeris.loadParameters(struct(), config_path), ...
                           'tetherFilterDemoSupport:Ephemeris:InvalidConfig');
        end

        function readsPathsFromEnvironmentWithoutConfigFile(tc)
            % The reader receives the environment paths only when no file exists.
            import tetherFilterDemoSupport.*
            clearDe440Environment(tc);
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            config_path = fullfile(folder.Folder, 'config.json');
            header_path = fullfile(folder.Folder, 'header.440');
            writelines("not a DE header", header_path);
            setenv('EMFRAME_DE440_HEADER', header_path);
            setenv('EMFRAME_DE440_ASCII', fullfile(folder.Folder, 'records.440'));
            tc.verifyError(@() Ephemeris.loadParameters(struct(), config_path), ...
                           'emframe:validation:InvalidDeHeader');
            writelines("{}", config_path);
            tc.verifyError(@() Ephemeris.loadParameters(struct(), config_path), ...
                           'tetherFilterDemoSupport:Ephemeris:InvalidConfig');
        end

    end
end

function clearDe440Environment(tc)
    % Unset the DE440 path variables for one test and restore them afterward.
    for name = ["EMFRAME_DE440_HEADER", "EMFRAME_DE440_ASCII"]
        tc.addTeardown(@setenv, name, getenv(name));
        setenv(name, '');
    end
end

function [parameters, config] = pulsatingScenarioInputs()
    [parameters, config] = inputs();
    config.truth_model = "ephemeris";
    config.ephemeris_parameters = parameters;
    config.length_scale = 384400;
    config.time_scale = 375190.258892627;
    config.tether_length_km = 200;
    config.spin_rate = 2 * pi / (55 * 60);
    config.tether_direction = [1; 2; 3] / sqrt(14);
    config.halo_state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
    config.duration = 0.003;
    config.spring_damper.initial_length = config.tether_length_km / config.length_scale;
    config.initial_sigma = struct('com_position', 100, 'com_velocity', 1, ...
                                  'relative_position', 0.01, ...
                                  'relative_velocity', 0.1, ...
                                  'payload_position', 100, ...
                                  'payload_velocity', 1);
end

function rotating = pulsatingToRotating(state, time, parameters)
    frame = tetherFilterDemoSupport.PulsatingScenario.frameScales(time, parameters);
    rotating = zeros(18, 1);
    for body = 1:3
        rows = (3 * body - 2):(3 * body);
        x = coa.frame.pulsatingToRotatingState([state(rows); state(rows + 9)], ...
                                               frame.separation, ...
                                               frame.separation_rate, frame.rate);
        rotating(rows) = x(1:3);
        rotating(rows + 9) = x(4:6);
    end
end

function data = addDeConstants(fixture)
    data = fixture.ephemeris;
    gm = fixture.constants.gm;
    combined_gm = [gm(1:3), gm(4) + gm(5), gm(6:11)];
    au = 149597870.7;
    data.constantNames = {'GMS', 'GM1', 'GM2', 'GMB', 'GM4', 'GM5', ...
                          'GM6', 'GM7', 'GM8', 'GM9', 'AU', 'EMRAT'};
    data.constantValues = [combined_gm * 86400^2 / au^3, au, gm(4) / gm(5)];
end

function [parameters, config, state] = inputs()
    fixture = refinementPointwiseInputs();
    force = emframe.makeForceModel(fixture.constants, [10, 399, 301], true);
    scales = struct('length', 384400, 'time', 375190.258892627);
    parameters = emframe.prepareScaledDynamics(fixture.ephemeris, ...
                                               [0, 172800], force, scales);
    config.mass_2_fraction = 0.3;
    config.tether_length_rate = 0;
    config.spring_damper = struct('initial_length', 0.08, ...
                                  'stiffness', 3, 'damping', 4);
    state = [0.6; 0.1; 0.12; 0.67; 0.04; 0.17; 0.8; 0.2; 0.1; ...
             0.02; 0.24; 0.01; 0.03; 0.2; 0.02; -0.02; 0.15; 0.1];
end

function derivative = freeDerivatives(tau, state, parameters)
    derivative = zeros(18, 1);
    for body = 1:3
        position_indices = (3 * body - 2):(3 * body);
        velocity_indices = position_indices + 9;
        body_state = [state(position_indices); state(velocity_indices)];
        body_derivative = emframe.embRotatingDerivative(tau, body_state, parameters);
        derivative(position_indices) = body_derivative(1:3);
        derivative(velocity_indices) = body_derivative(4:6);
    end
end

function relative = circularMoon(time, radius, rate)
    radial = [cos(rate * time); sin(rate * time); 0];
    transverse = [-sin(rate * time); cos(rate * time); 0];
    relative = radius * [radial, rate * transverse, -rate^2 * radial, ...
                         -rate^3 * transverse];
end

function state = circularBody(id, time, radius, rate, mu)
    relative = circularMoon(time, radius, rate);
    if id == 399
        weight = -mu;
    elseif id == 301
        weight = 1 - mu;
    else
        error('tetherFilterDemoEphemerisTruthTest:UnknownBody', ...
              'Unexpected body ID: %d.', id);
    end
    state = reshape(weight * relative(:, 1:2), 6, 1);
end
