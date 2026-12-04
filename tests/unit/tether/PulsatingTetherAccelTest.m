% Copyright (c) 2026 Andrew Binder

classdef PulsatingTetherAccelTest < matlab.unittest.TestCase
    methods (TestMethodSetup)

        function addPaths(tc)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function preservesPhysicalRadialLawAndMassBalance(tc)
            [x1, x2, eta, frame, reference, mu] = inputs();
            free = @(~, x) coa.orbit.cr3bp(x, mu);
            tether = @coa.tether.pulsatingTetherAccel;
            to_state = @coa.frame.pulsatingToRotatingState;
            to_accel = @coa.frame.pulsatingToRotatingAcceleration;
            acceleration = tether(0.3, x1, x2, eta, frame, reference, free);
            r1 = to_state(x1, frame.separation, frame.separation_rate, frame.rate);
            r2 = to_state(x2, frame.separation, frame.separation_rate, frame.rate);
            a1 = to_accel(acceleration(1:3), x1, frame.separation, ...
                          frame.separation_rate, frame.separation_accel, ...
                          frame.rate, frame.rate_dot);
            a2 = to_accel(acceleration(4:6), x2, frame.separation, ...
                          frame.separation_rate, frame.separation_accel, ...
                          frame.rate, frame.rate_dot);
            d = r2(1:3) - r1(1:3);
            v = r2(4:6) - r1(4:6);
            length = norm(d);
            direction = d / length;
            length_rate = dot(direction, v);
            curvature = (dot(v, v) - length_rate^2) / length;
            actual = dot(direction, a2 - a1) + curvature;
            expected = reference.acceleration - ...
                       reference.stiffness * (length - reference.length) - ...
                       reference.damping * (length_rate - reference.rate);
            balance = (1 - eta) * (acceleration(1:3) - free(0.3, x1)) + ...
                      eta * (acceleration(4:6) - free(0.3, x2));

            tc.verifyEqual(actual, expected, 'AbsTol', 1e-12);
            tc.verifyEqual(balance, zeros(3, 1), 'AbsTol', 1e-12);
        end

        function matchesExistingRotatingTether(tc)
            [x1, x2, eta, frame, reference, mu] = inputs();
            reference.acceleration = 0;
            free = @(~, x) coa.orbit.cr3bp(x, mu);
            tether = @coa.tether.pulsatingTetherAccel;
            to_state = @coa.frame.pulsatingToRotatingState;
            to_accel = @coa.frame.pulsatingToRotatingAcceleration;
            acceleration = tether(0.3, x1, x2, eta, frame, reference, free);
            r1 = to_state(x1, frame.separation, frame.separation_rate, frame.rate);
            r2 = to_state(x2, frame.separation, frame.separation_rate, frame.rate);
            actual = [to_accel(acceleration(1:3), x1, frame.separation, ...
                               frame.separation_rate, frame.separation_accel, ...
                               frame.rate, frame.rate_dot); ...
                      to_accel(acceleration(4:6), x2, frame.separation, ...
                               frame.separation_rate, frame.separation_accel, ...
                               frame.rate, frame.rate_dot)];
            rotating_free = @(t, x) rotatingFree(t, x, frame, free);
            legacy = @coa.tether.tetherSpringDamperAccel;
            expected = legacy(0, r1, r2, eta, reference.length, reference.rate, ...
                              reference.stiffness, reference.damping, rotating_free);

            tc.verifyEqual(actual, expected, 'AbsTol', 1e-12);
        end

        function jacobiansMatchFixedTimeFiniteDifferences(tc)
            [x1, x2, eta, frame, reference, mu] = inputs();
            free = @(~, x) coa.orbit.cr3bp(x, mu);
            tether = @coa.tether.pulsatingTetherAccel;
            packed = [x1(1:3); x2(1:3); x1(4:6); x2(4:6)];
            for case_index = 1:2
                if case_index == 2
                    frame.separation_rate = -0.06;
                    frame.separation_accel = 0.04;
                    frame.rate_dot = -1.5 * frame.rate * ...
                                     frame.separation_rate / frame.separation;
                    reference.rate = 0.04;
                    reference.acceleration = -0.02;
                end
                [~, da_dp, da_du] = tether(0.3, x1, x2, eta, frame, reference, free);
                numeric = zeros(6, 12);
                step = 1e-6;
                for k = 1:12
                    delta = zeros(12, 1);
                    delta(k) = step;
                    plus = packedAcceleration(packed + delta, eta, frame, ...
                                              reference, free);
                    minus = packedAcceleration(packed - delta, eta, frame, ...
                                               reference, free);
                    numeric(:, k) = (plus - minus) / (2 * step);
                end
                tc.verifyEqual([da_dp, da_du], numeric, 'AbsTol', 1e-7, 'RelTol', 1e-7);
            end
        end

        function fixedAndPhysicalUnitsAgree(tc)
            [x1, x2, eta, frame, reference, mu] = inputs();
            free = @(~, x) coa.orbit.cr3bp(x, mu);
            tether = @coa.tether.pulsatingTetherAccel;
            [scaled, scaled_dp, scaled_du, scaled_tension] = ...
                tether(0, x1, x2, eta, frame, reference, free);
            length_scale = 384400;
            time_scale = 375190;
            frame.separation = frame.separation * length_scale;
            frame.separation_rate = frame.separation_rate * length_scale / time_scale;
            frame.separation_accel = ...
                frame.separation_accel * length_scale / time_scale^2;
            frame.rate = frame.rate / time_scale;
            frame.rate_dot = frame.rate_dot / time_scale^2;
            reference.length = reference.length * length_scale;
            reference.rate = reference.rate * length_scale / time_scale;
            reference.acceleration = ...
                reference.acceleration * length_scale / time_scale^2;
            reference.stiffness = reference.stiffness / time_scale^2;
            reference.damping = reference.damping / time_scale;
            [physical, physical_dp, physical_du, physical_tension] = ...
                tether(0, x1, x2, eta, frame, reference, free);

            tc.verifyEqual(physical, scaled, 'AbsTol', 1e-12);
            tc.verifyEqual(physical_dp, scaled_dp, 'AbsTol', 1e-12);
            tc.verifyEqual(physical_du, scaled_du, 'AbsTol', 1e-12);
            tc.verifyEqual(physical_tension, scaled_tension, 'AbsTol', 1e-12);
        end

        function allowsPullAndPushWithSingleOutputCallback(tc)
            tether = @coa.tether.pulsatingTetherAccel;
            frame = struct('separation', 1, 'separation_rate', 0, ...
                           'separation_accel', 0, 'rate', 1, 'rate_dot', 0);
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

        function threeBodyRhsUsesSolverTimeRateAndKeepsPayloadFree(tc)
            [x1, x2, eta, frame, reference, mu] = inputs();
            x3 = [0.8; -0.1; 0.06; -0.03; 0.11; 0.02];
            state = [x1(1:3); x2(1:3); x3(1:3); x1(4:6); x2(4:6); x3(4:6)];
            free = @(~, x) coa.orbit.cr3bp(x, mu);
            rhs = @coa.tether.pulsatingTetheredThreeBodyRhs;
            actual = rhs(0.3, state, eta, frame, reference, free);
            tether = coa.tether.pulsatingTetherAccel(0.3, x1, x2, eta, ...
                                                     frame, reference, free);
            expected = frame.rate * [state(10:18); tether; free(0.3, x3)];
            tc.verifyEqual(actual, expected, 'AbsTol', 1e-14);
            state([7:9, 16:18]) = state([7:9, 16:18]) + 0.05;
            changed = rhs(0.3, state, eta, frame, reference, free);
            tc.verifyEqual(changed([1:6, 10:15]), actual([1:6, 10:15]), 'AbsTol', 0);
        end

        function rejectsCoincidentEndpointsAndInvalidFrame(tc)
            [x1, ~, eta, frame, reference, mu] = inputs();
            free = @(~, x) coa.orbit.cr3bp(x, mu);
            tether = @coa.tether.pulsatingTetherAccel;
            identifier = ...
                'coa:tether:pulsatingTetherRadialTarget:Coincident';
            tc.verifyError(@() tether(0, x1, x1, eta, frame, reference, free), ...
                           identifier);
            frame.rate_dot = NaN;
            x2 = x1 + [0.1; 0; 0; 0; 0; 0];
            tc.verifyError(@() tether(0, x1, x2, eta, frame, reference, free), ...
                           'MATLAB:pulsatingTetherAccel:expectedFinite');
        end

    end
end

function [x1, x2, eta, frame, reference, mu] = inputs()
    x1 = [0.45; 0.12; 0.16; 0.02; 0.24; 0.01];
    x2 = [0.62; 0.20; 0.12; 0.05; 0.18; -0.04];
    eta = 0.31;
    frame = struct('separation', 1.3, 'separation_rate', 0.08, ...
                   'separation_accel', -0.03, 'rate', 1.1, ...
                   'rate_dot', -1.5 * 1.1 * 0.08 / 1.3);
    reference = struct('length', 0.31, 'rate', -0.025, 'acceleration', 0.017, ...
                       'stiffness', 2.4, 'damping', 1.3);
    mu = 0.012150584;
end

function acceleration = packedAcceleration(packed, eta, frame, reference, free)
    state_1 = [packed(1:3); packed(7:9)];
    state_2 = [packed(4:6); packed(10:12)];
    tether = @coa.tether.pulsatingTetherAccel;
    acceleration = tether(0.3, state_1, state_2, eta, frame, reference, free);
end

function acceleration = rotatingFree(time, rotating, frame, free)
    to_state = @coa.frame.rotatingToPulsatingState;
    to_accel = @coa.frame.pulsatingToRotatingAcceleration;
    pulsating = to_state(rotating, frame.separation, frame.separation_rate, frame.rate);
    acceleration = to_accel(free(time, pulsating), pulsating, frame.separation, ...
                            frame.separation_rate, frame.separation_accel, ...
                            frame.rate, frame.rate_dot);
end

function acceleration = zeroAcceleration(~, ~)
    acceleration = zeros(3, 1);
end
