% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        TruthPropagationTest < matlab.unittest.TestCase
    % Tests for coa.sim initialization and pulsating ephemeris truth propagation
    % (eq:pf-scaled-frame, eq:pf-tether-initial-state, eq:pf-reference-length)
    methods (Test)

        function badTetherSettingsStopTheTruth(tc)
            % A tether reeled in to nothing before the end, and a spring that
            % pushes, must fail before any integration.
            [parameters, config] = testInputs.syntheticScenarioInputs();
            make = @(config) coa.sim.internal.initial.makeInitialState(config, ...
                                                                       parameters);
            reeled_in = config;
            reeled_in.tether_length_rate = ...
                -2 * config.spring_damper.initial_length / config.duration;
            tc.verifyError(@() make(reeled_in), 'MATLAB:validators:mustBePositive');
            pushing = config;
            pushing.spring_damper.stiffness = -1;
            tc.verifyError(@() make(pushing), 'MATLAB:validators:mustBeNonnegative');
        end

        function pulsatingTetherMatchesEphemerisTruth(tc)
            % At three epochs with a growing tether, the pulsating tether correction
            % mapped back to rotating accelerations must equal the fixed-scale reference
            % tetheredThreeBodyEkfPropagation for bodies 1 and 2.
            import coa.frame.pulsatingFrameScales
            import coa.orbit.ephemerisPulsatingAcceleration
            import coa.tether.pulsatingTetherAccel

            [parameters, config, state] = testInputs.syntheticEphemerisInputs();
            config.tether_length_rate = 0.01;
            force = parameters.force;
            total_gm = force.earth_gm + force.moon_gm;
            to_pulsating = @emframe.orbit.rotatingToPulsating;
            to_rotating_accel = @emframe.orbit.pulsatingToRotatingAcceleration;
            free = @(time, x) ephemerisPulsatingAcceleration(time, x, parameters);

            for time = [0, 0.12, 0.3]
                relative = parameters.ephemeris.moon(time);
                [separation, separation_rate, separation_accel, rate, rate_dot] = ...
                    pulsatingFrameScales(relative(:, 1:3), total_gm);
                frame = struct('separation', separation, ...
                               'separation_rate', separation_rate, ...
                               'separation_accel', separation_accel, ...
                               'rate', rate, 'rate_dot', rate_dot);
                reference = struct('length', config.spring_damper.initial_length + ...
                                   time * config.tether_length_rate, ...
                                   'rate', config.tether_length_rate, ...
                                   'acceleration', 0, ...
                                   'stiffness', config.spring_damper.stiffness, ...
                                   'damping', config.spring_damper.damping);
                x1 = to_pulsating(state(coa.util.bodyRows(1)), separation, ...
                                  separation_rate);
                x2 = to_pulsating(state(coa.util.bodyRows(2)), separation, ...
                                  separation_rate);
                acceleration = pulsatingTetherAccel(time, x1, x2, ...
                                                    config.mass_2_fraction, ...
                                                    frame, reference, free);
                actual = [to_rotating_accel(acceleration(1:3), x1, separation, ...
                                            separation_rate, separation_accel); ...
                          to_rotating_accel(acceleration(4:6), x2, separation, ...
                                            separation_rate, separation_accel)];
                truth = fixedFrameTruth(time, state, config, parameters);

                tc.verifyEqual(actual, truth(10:15), 'AbsTol', 1e-10);
            end
        end

        function parkedPayloadSitsOnTheScenarioCatchMechanism(tc)
            % The parked state keeps the scenario's initial tether and puts
            % the payload on body 2.
            import coa.sim.internal.initial.makeInitialState

            [parameters, config] = testInputs.syntheticScenarioInputs();
            parked = coa.sim.parkedPayloadState(config, parameters);
            initial = makeInitialState(config, parameters);
            tether_rows = [coa.util.bodyRows(1), coa.util.bodyRows(2)];

            tc.verifyEqual(parked(tether_rows), initial(tether_rows));
            tc.verifyEqual(parked(coa.util.bodyRows(3)), parked(coa.util.bodyRows(2)));
        end

        function pulsatingInitializationPreservesPhysicalSpinAndRate(tc)
            % In physical terms the pulsating initial state must have the configured
            % tether length and rate, and inertial relative velocity equal to the
            % hand-built spin cross separation plus radial rate.
            import coa.sim.internal.initial.makeInitialState

            [parameters, config] = testInputs.syntheticScenarioInputs();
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
            % Adding the ephemeris frame's true angular velocity (not just +z) to the
            % rotating relative velocity must give spin cross separation plus the radial
            % rate, with the mass-weighted center on the halo state.
            import coa.sim.internal.initial.initialTetherState

            [parameters, config] = testInputs.syntheticScenarioInputs();
            config.tether_length_rate = 0.001;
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
            % A right-hand side that blows up at t = 0.01 stops ode113 short of 0.02:
            % the truth propagator, and the integration both rendezvous legs use,
            % must raise the shared coa.util.integrateToEnd error id.
            import coa.sim.internal.truth.propagateTruth

            warning_id = 'MATLAB:ode113:IntegrationTolNotMet';
            fixture = matlab.unittest.fixtures.SuppressedWarningsFixture(warning_id);
            tc.applyFixture(fixture);
            failing_rhs = @(t, x) ones(size(x)) ./ (0.01 - t)^2;
            id = 'coa:util:integrateToEnd:IncompletePropagation';
            options = coa.sim.internal.truth.odeOptions();

            tc.verifyError(@() propagateTruth(zeros(18, 1), 0.02, ...
                                              failing_rhs), id);
            tc.verifyError(@() coa.compiled.sampleToEnd(failing_rhs, [0, 0.02], ...
                                                        zeros(6, 1), options), id);
        end

    end

    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function pulsatingTruthUsesTimeAndKeepsPayloadIndependent(tc)
            % The truth derivative must change with time, ignore a moved payload in the
            % tether rows, give the payload the single-body RHS, and raise the ephemeris
            % out-of-coverage error past the prepared window.
            import coa.sim.internal.initial.makeInitialState
            import coa.sim.internal.truth.truthRhsFunction

            [parameters, config] = testInputs.syntheticScenarioInputs();
            initial = makeInitialState(config, parameters);
            rhs = truthRhsFunction(config, parameters);
            first = rhs(0, initial);
            later = rhs(config.duration, initial);
            changed = initial;
            changed([7:9, 16:18]) = changed([7:9, 16:18]) + 0.02;
            changed_derivative = rhs(config.duration, changed);

            tc.verifyGreaterThan(norm(later - first), 1e-8);
            tc.verifyEqual(changed_derivative([1:6, 10:15]), ...
                           later([1:6, 10:15]), 'AbsTol', 0);
            single_body = emframe.dynamics.pulsatingRotating(config.duration, ...
                                                             initial([7:9, 16:18]), ...
                                                             parameters);

            tc.verifyEqual(later([7:9, 16:18]), single_body, 'AbsTol', 0);
            tc.verifyError(@() rhs(0.5, initial), ...
                           'emframe:de440:prepareScalar:PreparedOutOfCoverage');
            config.duration_s = 0.5 * config.time_scale;

            tc.verifyError(@() makeInitialState(config, parameters), ...
                           'emframe:de440:prepareScalar:PreparedOutOfCoverage');
        end

        function pulsatingTruthMatchesRotatingTrajectoryAndRendezvous(tc)
            % For a fixed and a shrinking tether, the pulsating truth mapped to rotating
            % must match the fixed-scale reference at nine evenly spaced times from the
            % start to the end, and the payload must end on body 2 (the rendezvous).
            import coa.sim.propagateScenario
            import coa.sim.internal.initial.initialTetherState
            import coa.sim.internal.initial.makeInitialState
            import coa.sim.internal.truth.propagateTruth

            [parameters, config] = testInputs.syntheticScenarioInputs();

            for tether_rate = [0, -0.001]
                config.tether_length_rate = tether_rate;
                fixed_rhs = @(time, x) fixedFrameTruth(time, x, config, parameters);
                payload_rhs = @(time, x) emframe.dynamics.embRotating(time, x, ...
                                                                      parameters);
                initial = makeInitialState(config, parameters);
                rotating_tether = initialTetherState(config, parameters);
                rotating_initial = rotatingRendezvous(rotating_tether, ...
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

function state = rotatingRendezvous(tether, duration, tether_rhs, payload_rhs)
    % The rendezvous state in rotating coordinates, integrated on its own: the
    % tether forward, then its catch end backward as a free body.
    parked = coa.sim.internal.initial.parkPayload(tether);
    forward = coa.sim.internal.truth.propagateTruth(parked, duration, tether_rhs);
    catch_state = forward.y([4:6, 13:15], end);
    backward = coa.util.integrateToEnd(payload_rhs, [duration, 0], catch_state, ...
                                       coa.sim.internal.truth.odeOptions());
    payload = backward.y(:, end);
    state = [tether(1:6); payload(1:3); tether(7:12); payload(4:6)];
end

function rotating = pulsatingToRotating(state, time, parameters)
    % Map an 18-element pulsating state to rotating at time with emframe's
    % converter, an independent check that does not reuse the production map
    % (coa.sim.reportingStates).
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
    % Fixed-scale rotating ephemeris truth, a reference for the pulsating
    % truth.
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
