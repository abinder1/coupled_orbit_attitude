% Copyright (c) 2026 Andrew Binder

classdef TruthPropagationTest < matlab.unittest.TestCase
    % Tests for coa.sim initialization and pulsating ephemeris truth propagation
    % (eq:pf-scaled-frame, eq:pf-tether-initial-state, eq:pf-reference-length)
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            addpath(fullfile(root, 'tests', 'support'));
            addpath(fullfile(root, 'tests', 'reference'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function pulsatingTetherMatchesEphemerisTruth(tc)
            % Check that pulsating tether matches ephemeris truth.
            import coa.frame.pulsatingFrameScales
            import coa.orbit.ephemerisPulsatingAcceleration
            import coa.tether.correction

            [parameters, config, state] = syntheticEphemerisInputs();
            config.tether_length_rate = 0.01;
            force = parameters.force;
            total_gm = force.earth_gm + force.moon_gm;
            to_pulsating = @emframe.orbit.rotatingToPulsating;
            to_rotating_accel = @emframe.orbit.pulsatingToRotatingAcceleration;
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
                x1 = to_pulsating([state(1:3); state(10:12)], length, length_rate);
                x2 = to_pulsating([state(4:6); state(13:15)], length, length_rate);
                acceleration = correction(time, x1, x2, ...
                                          config.mass_2_fraction, ...
                                          frame, reference, free);
                actual = [to_rotating_accel(acceleration(1:3), x1, length, ...
                                            length_rate, length_accel); ...
                          to_rotating_accel(acceleration(4:6), x2, length, ...
                                            length_rate, length_accel)];
                truth = fixedFrameTruth(time, state, config, parameters);

                tc.verifyEqual(actual, truth(10:15), 'AbsTol', 1e-10);
            end
        end

        function pulsatingInitializationPreservesPhysicalSpinAndRate(tc)
            % Check that pulsating initialization preserves physical spin and rate.
            import coa.sim.internal.initial.makeInitialState

            [parameters, config] = syntheticScenarioInputs();
            config.tether_length_rate = -0.001;
            initial = makeInitialState(config, parameters);
            frame = coa.frame.scales(0, parameters);
            d = initial(4:6) - initial(1:3);
            w = initial(13:15) - initial(10:12);
            separation = frame.separation * d;
            relative_velocity = frame.separation_rate * d + ...
                                frame.separation * w;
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

        function initialTetherSpinUsesActualFrameRate(tc)
            % Check that initial tether spin uses actual frame rate.
            import coa.sim.internal.initial.initialTetherState

            [parameters, config, ~] = syntheticEphemerisInputs();
            config.length_scale = 384400;
            config.time_scale = 375190.258892627;
            config.tether_length_km = 200;
            config.spin_rate = 2 * pi / (55 * 60);
            config.tether_direction = [1; 2; 3] / sqrt(14);
            config.tether_length_rate = 0.001;
            config.halo_state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            tether = initialTetherState(config, parameters);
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

        function rejectsIncompleteRendezvousAndTruthPropagation(tc)
            % Check that it rejects incomplete rendezvous and truth propagation.
            import coa.sim.internal.estimate.propagateFilter
            import coa.sim.internal.truth.propagateTruth
            import coa.sim.internal.truth.rendezvousState

            warning_id = 'MATLAB:ode113:IntegrationTolNotMet';
            fixture = matlab.unittest.fixtures.SuppressedWarningsFixture(warning_id);
            tc.applyFixture(fixture);
            failing_rhs = @(t, x) ones(size(x)) ./ (0.01 - t)^2;
            zero_rhs = @(~, x) zeros(size(x));
            tether = zeros(12, 1);
            id = 'coa:sim:internal:rendezvousState:TetherIncomplete';

            tc.verifyError(@() rendezvousState(tether, 0.02, failing_rhs, ...
                                               zero_rhs), id);
            id = 'coa:sim:internal:rendezvousState:PayloadIncomplete';

            tc.verifyError(@() rendezvousState(tether, 0.02, zero_rhs, ...
                                               failing_rhs), id);
            id = 'coa:sim:internal:propagateTruth:IncompleteTruthPropagation';

            tc.verifyError(@() propagateTruth(zeros(18, 1), 0.02, ...
                                              failing_rhs), id);
            id = 'coa:sim:internal:propagateFilter:IncompletePropagation';
            propagate = @() propagateFilter(failing_rhs, [0, 0.02], zeros(18, 1), ...
                                            odeset('RelTol', 1e-10));
            tc.verifyError(propagate, id);
        end

    end

    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function pulsatingTruthUsesTimeAndKeepsPayloadIndependent(tc)
            % Check that pulsating truth uses time and keeps payload independent.
            import coa.sim.internal.initial.makeInitialState
            import coa.sim.internal.truth.singleBodyFunction
            import coa.sim.internal.truth.truthDynamicsFunction

            [parameters, config] = syntheticScenarioInputs();
            initial = makeInitialState(config, parameters);
            rhs = truthDynamicsFunction(config, parameters);
            first = rhs(0, initial);
            later = rhs(config.duration, initial);
            changed = initial;
            changed([7:9, 16:18]) = changed([7:9, 16:18]) + 0.02;
            changed_derivative = rhs(config.duration, changed);

            tc.verifyGreaterThan(norm(later - first), 1e-8);
            tc.verifyEqual(changed_derivative([1:6, 10:15]), ...
                           later([1:6, 10:15]), 'AbsTol', 0);
            single_rhs = singleBodyFunction(parameters);

            tc.verifyEqual(later([7:9, 16:18]), ...
                           single_rhs(config.duration, initial([7:9, 16:18])), ...
                           'AbsTol', 0);
            tc.verifyError(@() rhs(0.5, initial), ...
                           'emframe:de440:prepareScalar:PreparedOutOfCoverage');
            config.duration_s = 0.5 * config.time_scale;

            tc.verifyError(@() makeInitialState(config, parameters), ...
                           'emframe:de440:prepareScalar:PreparedOutOfCoverage');
        end

        function pulsatingTruthMatchesRotatingTrajectoryAndRendezvous(tc)
            % Check that pulsating truth matches rotating trajectory and rendezvous.
            import coa.sim.propagateScenario
            import coa.sim.internal.initial.initialTetherState
            import coa.sim.internal.initial.makeInitialState
            import coa.sim.internal.truth.propagateTruth
            import coa.sim.internal.truth.rendezvousState

            [parameters, config] = syntheticScenarioInputs();

            for tether_rate = [0, -0.001]
                config.tether_length_rate = tether_rate;
                fixed_rhs = @(time, x) fixedFrameTruth(time, x, config, parameters);
                payload_rhs = @(time, x) emframe.dynamics.embRotating(time, x, ...
                                                                      parameters);
                initial = makeInitialState(config, parameters);
                rotating_tether = initialTetherState(config, parameters);
                rotating_initial = rendezvousState(rotating_tether, ...
                                                   config.duration, ...
                                                   fixed_rhs, payload_rhs);
                mapped_initial = pulsatingToRotating(initial, 0, parameters);

                tc.verifyEqual(mapped_initial, rotating_initial, 'AbsTol', 1e-9);

                pulsating = propagateScenario(initial, config, parameters);
                rotating.truth_solution = propagateTruth(mapped_initial, ...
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

    end
end

function rotating = pulsatingToRotating(state, time, parameters)
    % Map an 18-element pulsating state to rotating at time.
    frame = coa.frame.scales(time, parameters);
    rotating = zeros(18, 1);

    for body = 1:3
        rows = coa.util.bodyRows(body);
        rotating(rows) = emframe.orbit.pulsatingToRotating(state(rows), ...
                                                           frame.separation, ...
                                                           frame.separation_rate);
    end
end

function derivative = fixedFrameTruth(time, state, config, parameters)
    % Fixed-scale rotating ephemeris truth, the former demo option, kept as a
    % reference for the pulsating truth.
    accel_fn = @(t, body_state) rotatingAcceleration(t, body_state, parameters);
    model = struct('mass_2_fraction', config.mass_2_fraction, ...
                   'tether_length_rate', config.tether_length_rate, ...
                   'accel_fn', accel_fn, 'spring_damper', config.spring_damper);
    derivative = tetheredThreeBodyEkfPropagation(time, state, model);
end

function acceleration = rotatingAcceleration(time, state, parameters)
    % Ephemeris acceleration of one body in rotating coordinates.
    derivative = emframe.dynamics.embRotating(time, state, parameters);
    acceleration = derivative(4:6);
end
