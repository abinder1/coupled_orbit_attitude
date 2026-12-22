% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PulsatingTetherAccelTest < matlab.unittest.TestCase
    % Tests for coa.tether.pulsatingTetherAccel (eq:pf-tether-geometry,
    % eq:pf-radial-identity, eq:pf-pulsating-radial-target, eq:pf-tension,
    % eq:pf-corrected-accelerations, eq:pf-rate-partials, eq:pf-curvature-partials,
    % eq:pf-effective-gains, eq:pf-target-partials,
    % eq:pf-tension-geometry-partials, eq:pf-tension-partials,
    % eq:pf-correction-partials, eq:pf-endpoint-jacobians)
    methods (Test)

        function preservesPhysicalRadialLawAndMassBalance(tc)
            % Converted to rotating coordinates, radial relative acceleration plus
            % curvature must equal the spring-damper target law, and the mass-weighted
            % correction (1 - eta) da1 + eta da2 must vanish (internal force).
            in = testInputs.pulsatingTether();
            x1 = in.state(coa.util.bodyRows(1));
            x2 = in.state(coa.util.bodyRows(2));
            tether = @coa.tether.pulsatingTetherAccel;
            to_state = @emframe.orbit.pulsatingToRotating;
            to_accel = @emframe.orbit.pulsatingToRotatingAcceleration;
            acceleration = tether(0.3, x1, x2, in.eta, in.frame, in.reference, ...
                                  in.free);
            r1 = to_state(x1, in.frame.separation, in.frame.separation_rate);
            r2 = to_state(x2, in.frame.separation, in.frame.separation_rate);
            a1 = to_accel(acceleration(1:3), x1, in.frame.separation, ...
                          in.frame.separation_rate, in.frame.separation_accel);
            a2 = to_accel(acceleration(4:6), x2, in.frame.separation, ...
                          in.frame.separation_rate, in.frame.separation_accel);
            d = r2(1:3) - r1(1:3);
            v = r2(4:6) - r1(4:6);
            tether_length = norm(d);
            direction = d / tether_length;
            length_rate = dot(direction, v);
            curvature = (dot(v, v) - length_rate^2) / tether_length;
            actual = dot(direction, a2 - a1) + curvature;
            expected = in.reference.acceleration - ...
                       in.reference.stiffness * ...
                       (tether_length - in.reference.length) - ...
                       in.reference.damping * (length_rate - in.reference.rate);
            balance = (1 - in.eta) * (acceleration(1:3) - in.free(0.3, x1)) + ...
                      in.eta * (acceleration(4:6) - in.free(0.3, x2));

            tc.verifyEqual(actual, expected, 'AbsTol', 1e-12);
            tc.verifyEqual(balance, zeros(3, 1), 'AbsTol', 1e-12);
        end

        function matchesExistingRotatingTether(tc)
            % With zero reference acceleration, the result in the rotating frame must
            % equal coa.tether.springDamperAccel, an independent implementation, run on
            % the same pair in rotating coordinates.
            in = testInputs.pulsatingTether();
            in.reference.acceleration = 0;
            x1 = in.state(coa.util.bodyRows(1));
            x2 = in.state(coa.util.bodyRows(2));
            tether = @coa.tether.pulsatingTetherAccel;
            to_state = @emframe.orbit.pulsatingToRotating;
            to_accel = @emframe.orbit.pulsatingToRotatingAcceleration;
            acceleration = tether(0.3, x1, x2, in.eta, in.frame, in.reference, ...
                                  in.free);
            r1 = to_state(x1, in.frame.separation, in.frame.separation_rate);
            r2 = to_state(x2, in.frame.separation, in.frame.separation_rate);
            actual = [to_accel(acceleration(1:3), x1, in.frame.separation, ...
                               in.frame.separation_rate, ...
                               in.frame.separation_accel); ...
                      to_accel(acceleration(4:6), x2, in.frame.separation, ...
                               in.frame.separation_rate, ...
                               in.frame.separation_accel)];
            rotating_free = @(t, x) rotatingFree(t, x, in.frame, in.free);
            rotating_tether = @coa.tether.springDamperAccel;
            expected = rotating_tether(0, r1, r2, in.eta, in.reference.length, ...
                                       in.reference.rate, in.reference.stiffness, ...
                                       in.reference.damping, rotating_free);

            tc.verifyEqual(actual, expected, 'AbsTol', 1e-12);
        end

        function jacobiansMatchFixedTimeFiniteDifferences(tc)
            % Analytic position and velocity Jacobians must match central differences at
            % fixed time, for the shared inputs and again with different frame and
            % reference rates and accelerations.
            in = testInputs.pulsatingTether();
            x1 = in.state(coa.util.bodyRows(1));
            x2 = in.state(coa.util.bodyRows(2));
            tether = @coa.tether.pulsatingTetherAccel;
            packed = [x1(1:3); x2(1:3); x1(4:6); x2(4:6)];

            for case_index = 1:2
                if case_index == 2
                    in.frame.separation_rate = -0.06;
                    in.frame.separation_accel = 0.04;
                    in.reference.rate = 0.04;
                    in.reference.acceleration = -0.02;
                end

                [~, da_dp, da_du] = tether(0.3, x1, x2, in.eta, in.frame, ...
                                           in.reference, in.free);
                accel = @(p) packedAcceleration(p, in);
                verifyCentralDifferenceJacobian(tc, [da_dp, da_du], accel, packed, ...
                                                "step", 1e-6);
            end
        end

        function fixedAndPhysicalUnitsAgree(tc)
            % Re-expressing the inputs in km and seconds (the default ScenarioConfig
            % Earth-Moon units) must rescale the accelerations, Jacobians and tension by
            % the matching powers of the time scale, so the two unit systems agree.
            in = testInputs.pulsatingTether();
            x1 = in.state(coa.util.bodyRows(1));
            x2 = in.state(coa.util.bodyRows(2));
            tether = @coa.tether.pulsatingTetherAccel;
            [scaled, scaled_dp, scaled_du, scaled_tension] = ...
                tether(0, x1, x2, in.eta, in.frame, in.reference, in.free);
            config = coa.sim.ScenarioConfig();
            length_scale = config.length_scale;
            time_scale = config.time_scale;
            % Pulsating positions are unitless; velocities and the callback
            % acceleration carry 1/time and 1/time^2.
            x1 = [x1(1:3); x1(4:6) / time_scale];
            x2 = [x2(1:3); x2(4:6) / time_scale];
            free = @(~, x) physicalCr3bp(x, in.mu, time_scale);
            frame = in.frame;
            frame.separation = frame.separation * length_scale;
            frame.separation_rate = frame.separation_rate * length_scale / time_scale;
            frame.separation_accel = ...
                frame.separation_accel * length_scale / time_scale^2;
            reference = in.reference;
            reference.length = reference.length * length_scale;
            reference.rate = reference.rate * length_scale / time_scale;
            reference.acceleration = ...
                reference.acceleration * length_scale / time_scale^2;
            reference.stiffness = reference.stiffness / time_scale^2;
            reference.damping = reference.damping / time_scale;
            [physical, physical_dp, physical_du, physical_tension] = ...
                tether(0, x1, x2, in.eta, frame, reference, free);

            tc.verifyEqual(physical * time_scale^2, scaled, 'AbsTol', 1e-12);
            tc.verifyEqual(physical_dp * time_scale^2, scaled_dp, 'AbsTol', 1e-12);
            tc.verifyEqual(physical_du * time_scale, scaled_du, 'AbsTol', 1e-12);
            tc.verifyEqual(physical_tension * time_scale^2, scaled_tension, ...
                           'AbsTol', 1e-12);
        end

        function allowsPullAndPushWithSingleOutputCallback(tc)
            % Zero free acceleration from a one-output callback: a tether longer than
            % its reference pulls body 1 toward body 2, and a shorter one pushes it
            % away.
            tether = @coa.tether.pulsatingTetherAccel;
            frame = struct('separation', 1, 'separation_rate', 0, ...
                           'separation_accel', 0);
            reference = struct('length', 0.5, 'rate', 0, 'acceleration', 0, ...
                               'stiffness', 1, 'damping', 0);
            x1 = zeros(6, 1);
            x2 = [1; 0; 0; 0; 0; 0];
            pull = tether(0, x1, x2, 0.5, frame, reference, @zeroAcceleration);
            reference.length = 2;
            push = tether(0, x1, x2, 0.5, frame, reference, @zeroAcceleration);

            tc.verifyGreaterThan(pull(1), 0);
            tc.verifyLessThan(push(1), 0);
        end

        function threeBodyRhsStacksVelocitiesAndKeepsPayloadFree(tc)
            % The derivative must be [velocities; coa.tether.pulsatingTetherAccel for
            % bodies 1 and 2; free acceleration of body 3], and moving body 3 must leave
            % the pair's rows exactly unchanged.
            in = testInputs.pulsatingTether();
            state = in.state;
            x1 = state(coa.util.bodyRows(1));
            x2 = state(coa.util.bodyRows(2));
            x3 = state(coa.util.bodyRows(3));
            rhs = @coa.tether.threeBodyRhs;
            actual = rhs(0.3, state, in.eta, in.frame, in.reference, in.free);
            tether = coa.tether.pulsatingTetherAccel(0.3, x1, x2, in.eta, ...
                                                     in.frame, in.reference, in.free);
            expected = [state(10:18); tether; in.free(0.3, x3)];

            tc.verifyEqual(actual, expected, 'AbsTol', 1e-14);
            state([7:9, 16:18]) = state([7:9, 16:18]) + 0.05;
            changed = rhs(0.3, state, in.eta, in.frame, in.reference, in.free);

            tc.verifyEqual(changed([1:6, 10:15]), actual([1:6, 10:15]), 'AbsTol', 0);
        end

        function rejectsCoincidentEndpointsAndInvalidFrame(tc)
            % Coincident endpoints must raise coa:tether:radialTarget:Coincident, and a
            % NaN frame acceleration the expectedFinite validator error.
            in = testInputs.pulsatingTether();
            x1 = in.state(coa.util.bodyRows(1));
            tether = @coa.tether.pulsatingTetherAccel;
            identifier = ...
                'coa:tether:radialTarget:Coincident';
            tc.verifyError(@() tether(0, x1, x1, in.eta, in.frame, in.reference, ...
                                      in.free), identifier);
            in.frame.separation_accel = NaN;
            x2 = x1 + [0.1; 0; 0; 0; 0; 0];

            tc.verifyError(@() tether(0, x1, x2, in.eta, in.frame, in.reference, ...
                                      in.free), ...
                           'MATLAB:pulsatingTetherAccel:expectedFinite');
        end

    end
end

function acceleration = packedAcceleration(packed, model)
    % Tether accelerations for packed [p1; p2; v1; v2], for finite differences.
    % model is a testInputs.pulsatingTether struct (eta, frame, reference, free).
    state_1 = [packed(1:3); packed(7:9)];
    state_2 = [packed(4:6); packed(10:12)];
    tether = @coa.tether.pulsatingTetherAccel;
    acceleration = tether(0.3, state_1, state_2, model.eta, model.frame, ...
                          model.reference, model.free);
end

function acceleration = rotatingFree(time, rotating, frame, free)
    % Rotating-frame free acceleration from a pulsating callback, for the rotating
    % comparison.
    to_state = @emframe.orbit.rotatingToPulsating;
    to_accel = @emframe.orbit.pulsatingToRotatingAcceleration;
    pulsating = to_state(rotating, frame.separation, frame.separation_rate);
    acceleration = to_accel(free(time, pulsating), pulsating, frame.separation, ...
                            frame.separation_rate, frame.separation_accel);
end

function [a, a_dp, a_dv] = physicalCr3bp(state, mu, time_scale)
    % CR3BP in solver time, re-expressed for a state whose velocity is per
    % physical time unit.
    [a, a_dp, a_dv] = coa.orbit.cr3bp([state(1:3); state(4:6) * time_scale], mu);
    a = a / time_scale^2;
    a_dp = a_dp / time_scale^2;
    a_dv = a_dv / time_scale;
end

function acceleration = zeroAcceleration(~, ~)
    % Free acceleration of zero, so only the tether acts.
    acceleration = zeros(3, 1);
end
