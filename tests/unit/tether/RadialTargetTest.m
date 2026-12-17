% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        RadialTargetTest < matlab.unittest.TestCase
    % Tests for coa.tether.radialTarget (eq:pf-tether-dimensional-length,
    % eq:pf-spring-damper-target, eq:pf-scaled-tether)
    methods (Test)

        function fixedPhysicalLengthUsesChangingPulsatingLength(tc)
            % A 200 km tether held at fixed physical length at two Earth-Moon
            % separations: the dimensional length, zero rate and zero target hold, while
            % the pulsating (nondimensional) length must differ.
            target = @coa.tether.radialTarget;
            direction = [1; 2; 2] / 3;
            tether_length = 200;
            separation_rate = 0.1;
            separations = [350000, 420000];
            pulsating_lengths = zeros(1, 2);

            for k = 1:2
                separation = separations(k);
                ell = tether_length / separation;
                ell_rate = -separation_rate * ell / separation;
                relative = [ell * direction; ell_rate * direction];
                [accel, actual_length, actual_rate, pulsating_lengths(k)] = ...
                    target(relative, separation, separation_rate, ...
                           tether_length, 0, 0, 1e-5, 0.01);

                tc.verifyEqual(actual_length, tether_length, 'AbsTol', 1e-12);
                tc.verifyEqual(actual_rate, 0, 'AbsTol', 1e-15);
                tc.verifyEqual(accel, 0, 'AbsTol', 1e-14);
            end

            tc.verifyNotEqual(pulsating_lengths(1), pulsating_lengths(2));
        end

        function preservesDimensionalReferenceAndRate(tc)
            % A relative state built by hand from a known length, rate and direction,
            % plus a transverse velocity that must not leak into the rate: every output
            % is recovered and the target matches the spring-damper law.
            target = @coa.tether.radialTarget;
            separation = 400000;
            separation_rate = 0.1;
            tether_length = 220;
            length_rate = -0.03;
            reference = 200;
            reference_rate = -0.02;
            reference_accel = 2e-6;
            stiffness = 2e-5;
            damping = 0.01;
            direction = [1; 2; 2] / 3;
            ell = tether_length / separation;
            ell_rate = (length_rate - separation_rate * ell) / separation;
            transverse = [2; -1; 0] / sqrt(5);
            relative = [ell * direction; ell_rate * direction + 0.0002 * transverse];
            [accel, actual_length, actual_rate, actual_ell, actual_direction, ...
             actual_ell_rate] = target(relative, separation, separation_rate, ...
                                       reference, reference_rate, reference_accel, ...
                                       stiffness, damping);
            expected = reference_accel - stiffness * (tether_length - reference) - ...
                       damping * (length_rate - reference_rate);

            tc.verifyEqual(actual_length, tether_length, 'AbsTol', 1e-12);
            tc.verifyEqual(actual_rate, length_rate, 'AbsTol', 1e-14);
            tc.verifyEqual(actual_ell, ell, 'AbsTol', 1e-15);
            tc.verifyEqual(actual_direction, direction, 'AbsTol', 1e-14);
            tc.verifyEqual(actual_ell_rate, ell_rate, 'AbsTol', 1e-14);
            tc.verifyEqual(accel, expected, 'AbsTol', 1e-14);
        end

        function fixedAndPhysicalUnitsAgree(tc)
            % The same case in km and seconds and in nondimensional units (the
            % default ScenarioConfig Earth-Moon units): dimensional outputs rescale by
            % the unit factors, and the unitless pulsating length and direction match
            % exactly.
            target = @coa.tether.radialTarget;
            relative = [0.0005; 0.0001; -0.0002; 0.01; -0.02; 0.03];
            separation = 400000;
            separation_rate = 0.1;
            reference = 200;
            reference_rate = -0.02;
            reference_accel = 2e-6;
            stiffness = 2e-5;
            damping = 0.01;
            config = coa.sim.ScenarioConfig();
            length_scale = config.length_scale;
            time_scale = config.time_scale;
            [a_phys, d_phys, v_phys, ell_phys, e_phys, u_phys] = ...
                target(relative, separation, separation_rate, reference, ...
                       reference_rate, reference_accel, stiffness, damping);
            scaled_relative = [relative(1:3); relative(4:6) * time_scale];
            [a_scaled, d_scaled, v_scaled, ell_scaled, e_scaled, u_scaled] = ...
                target(scaled_relative, separation / length_scale, ...
                       separation_rate * time_scale / length_scale, ...
                       reference / length_scale, reference_rate * time_scale / ...
                       length_scale, reference_accel * time_scale^2 / length_scale, ...
                       stiffness * time_scale^2, damping * time_scale);

            tc.verifyEqual(a_phys, a_scaled * length_scale / time_scale^2, ...
                           'RelTol', 1e-14);
            tc.verifyEqual(d_phys, d_scaled * length_scale, 'RelTol', 1e-14);
            tc.verifyEqual(v_phys, v_scaled * length_scale / time_scale, ...
                           'RelTol', 1e-14);
            tc.verifyEqual(ell_phys, ell_scaled, 'AbsTol', 0);
            tc.verifyEqual(e_phys, e_scaled, 'AbsTol', 0);
            tc.verifyEqual(u_phys * time_scale, u_scaled, 'RelTol', 1e-14);
        end

        function matchesExistingRotatingSpringDamper(tc)
            % Mapped to dimensional rotating states, the radial acceleration plus
            % curvature from coa.tether.springDamperAccel in free space, an independent
            % implementation, must equal this target.
            target = @coa.tether.radialTarget;
            % Relative velocity in 1/s, comparable to a 200 km tether's spin.
            relative = [0.0005; 0.0001; -0.0002; 2.5e-6 * [0.01; -0.02; 0.03]];
            separation = 400000;
            separation_rate = 0.1;
            reference = 200;
            reference_rate = -0.02;
            stiffness = 2e-5;
            damping = 0.01;
            [desired, tether_length, length_rate, ~, direction] = ...
                target(relative, separation, separation_rate, reference, ...
                       reference_rate, 0, stiffness, damping);
            position_1 = [20000; -10000; 15000];
            velocity_1 = [0.2; -0.1; 0.04];
            delta_position = separation * relative(1:3);
            delta_velocity = separation_rate * relative(1:3) + ...
                             separation * relative(4:6);
            state_1 = [position_1; velocity_1];
            state_2 = [position_1 + delta_position; velocity_1 + delta_velocity];
            free_accel = @(~, ~) zeros(3, 1);
            tether_accel = @coa.tether.springDamperAccel;
            acceleration = tether_accel(0, state_1, state_2, 0.3, ...
                                        reference, reference_rate, stiffness, ...
                                        damping, free_accel);
            curvature = (dot(delta_velocity, delta_velocity) - length_rate^2) / ...
                        tether_length;
            actual = dot(direction, acceleration(4:6) - acceleration(1:3)) + curvature;

            tc.verifyEqual(actual, desired, 'AbsTol', 1e-13);
        end

        function rejectsInvalidInputs(tc)
            % A zero relative position raises the Coincident error id, a zero separation
            % mustBePositive, and a negative stiffness mustBeNonnegative.
            target = @coa.tether.radialTarget;
            coincident = [zeros(3, 1); ones(3, 1)];
            identifier = ...
                'coa:tether:radialTarget:Coincident';
            tc.verifyError(@() target(coincident, 1, 0, 1, 0, 0, 1, 1), identifier);
            relative = [1; 0; 0; 0; 0; 0];

            tc.verifyError(@() target(relative, 0, 0, 1, 0, 0, 1, 1), ...
                           'MATLAB:validators:mustBePositive');
            tc.verifyError(@() target(relative, 1, 0, 1, 0, 0, -1, 1), ...
                           'MATLAB:validators:mustBeNonnegative');
        end

    end
end
