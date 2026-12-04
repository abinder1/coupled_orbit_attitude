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
                truth = fixedFrameTruth(time, state, config, parameters);
                tc.verifyEqual(actual, truth(10:15), 'AbsTol', 1e-10);
            end
        end

        function comparesAccelerationsAtTruthStates(tc)
            import tetherFilterDemoSupport.*
            [parameters, config, state] = inputs();
            config.ephemeris_parameters = parameters;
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
        end

        function pulsatingTruthMatchesRotatingTrajectoryAndRendezvous(tc)
            import tetherFilterDemoSupport.*
            [parameters, config] = pulsatingScenarioInputs();
            for tether_rate = [0, -0.001]
                config.tether_length_rate = tether_rate;
                fixed_rhs = @(time, x) fixedFrameTruth(time, x, config, parameters);
                payload_rhs = @(time, x) emframe.embRotatingDerivative(time, x, ...
                                                                       parameters);
                initial = PulsatingScenario.makeInitialState(config);
                rotating_tether = Scenario.initialTetherState(config);
                rotating_initial = Scenario.rendezvousState(rotating_tether, ...
                                                            config.duration, ...
                                                            fixed_rhs, payload_rhs);
                mapped_initial = pulsatingToRotating(initial, 0, parameters);
                tc.verifyEqual(mapped_initial, rotating_initial, 'AbsTol', 1e-9);

                pulsating = PulsatingScenario.propagateScenario(initial, config);
                rotating.truth_solution = Scenario.propagateTruth(mapped_initial, ...
                                                                  config.duration, ...
                                                                  fixed_rhs);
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
            rng(12);
            fixed = fixedFrameUpdate(rotating_prior, rotating_P, rotating_truth, ...
                                     covariances, config);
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
            config.ephemeris_parameters = parameters;
            config.length_scale = 384400;
            config.time_scale = 375190.258892627;
            config.tether_length_km = 200;
            config.spin_rate = 2 * pi / (55 * 60);
            config.tether_direction = [1; 2; 3] / sqrt(14);
            config.tether_length_rate = 0.001;
            config.halo_state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            tether = Scenario.initialTetherState(config);
            [~, frame_rate] = ...
                emframe.orbit.earthMoonFrameKinematics(parameters.ephemeris.moon(0));
            separation = tether(4:6) - tether(1:3);
            rotating_relative_velocity = tether(10:12) - tether(7:9);
            inertial_relative_velocity = rotating_relative_velocity + ...
                                         cross(frame_rate, separation);
            spin = [0; 0; config.spin_rate * config.time_scale];
            expected = cross(spin, separation) + ...
                       config.tether_length_rate * separation / norm(separation);
            eta = config.mass_2_fraction;

            tc.verifyEqual(inertial_relative_velocity, expected, 'AbsTol', 1e-12);
            tc.verifyEqual((1 - eta) * tether(1:3) + eta * tether(4:6), ...
                           config.halo_state(1:3), 'AbsTol', 1e-14);
            tc.verifyEqual((1 - eta) * tether(7:9) + eta * tether(10:12), ...
                           config.halo_state(4:6), 'AbsTol', 1e-14);
            tc.verifyGreaterThan(abs(frame_rate(1)), 1e-8);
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

function derivative = fixedFrameTruth(time, state, config, parameters)
    % Fixed-scale rotating ephemeris truth, the former demo option, kept as a
    % reference for the pulsating truth.
    accel_fn = @(t, body_state) rotatingAcceleration(t, body_state, parameters);
    propagate = @coa.orbit.tetheredThreeBodyEkfPropagation;
    derivative = propagate(time, state, config.mass_2_fraction, ...
                           config.tether_length_rate, accel_fn, struct(), ...
                           config.spring_damper);
end

function acceleration = rotatingAcceleration(time, state, parameters)
    derivative = emframe.embRotatingDerivative(time, state, parameters);
    acceleration = derivative(4:6);
end

function update = fixedFrameUpdate(prior_state, prior_covariance, truth_state, ...
                                   covariances, config)
    % Filter.measurementUpdate with the sensors applied directly to fixed-scale
    % rotating states, as the former fixed-frame demo option did.
    mask = config.measurement_mask;
    model = @(state) coa.meas.measurementModels(state, mask, covariances);
    [true_measurement, ~, noise_covariance] = model(truth_state);
    noise_chol = chol(noise_covariance, 'lower');
    observation = true_measurement + noise_chol * randn(size(true_measurement));
    [~, angle_rows] = coa.meas.measurementGroups(mask);
    [posterior_state, posterior_covariance, update] = ...
        coa.filter.ekfUpdate(prior_state, prior_covariance, observation, model, ...
                             angle_rows, config.ekf_iterations);
    update.posterior_state = posterior_state;
    update.posterior_covariance = posterior_covariance;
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
