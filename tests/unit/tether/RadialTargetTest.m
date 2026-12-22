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
            direction = [1; 2; 2] / 3;
            tether_length = 200;
            separation_rate = 0.1;
            separations = [350000, 420000];
            pulsating_lengths = zeros(1, 2);
            reference = struct('length', tether_length, 'rate', 0, ...
                               'acceleration', 0, 'stiffness', 1e-5, ...
                               'damping', 0.01);

            for k = 1:2
                separation = separations(k);
                ell = tether_length / separation;
                ell_rate = -separation_rate * ell / separation;
                relative = [ell * direction; ell_rate * direction];
                frame = struct('separation', separation, ...
                               'separation_rate', separation_rate);
                target = coa.tether.radialTarget(relative, frame, reference);
                pulsating_lengths(k) = target.pulsating_length;

                tc.verifyEqual(target.tether_length, tether_length, 'AbsTol', 1e-12);
                tc.verifyEqual(target.tether_rate, 0, 'AbsTol', 1e-15);
                tc.verifyEqual(target.desired_accel, 0, 'AbsTol', 1e-14);
            end

            tc.verifyNotEqual(pulsating_lengths(1), pulsating_lengths(2));
        end

        function preservesDimensionalReferenceAndRate(tc)
            % A relative state built by hand from a known length, rate and direction,
            % plus a transverse velocity that must not leak into the rate: every field
            % is recovered and the target matches the spring-damper law.
            [frame, reference] = physicalCase();
            tether_length = 220;
            length_rate = -0.03;
            direction = [1; 2; 2] / 3;
            ell = tether_length / frame.separation;
            ell_rate = (length_rate - frame.separation_rate * ell) / frame.separation;
            transverse = [2; -1; 0] / sqrt(5);
            relative = [ell * direction; ell_rate * direction + 0.0002 * transverse];
            target = coa.tether.radialTarget(relative, frame, reference);
            expected = reference.acceleration - ...
                       reference.stiffness * (tether_length - reference.length) - ...
                       reference.damping * (length_rate - reference.rate);

            tc.verifyEqual(target.tether_length, tether_length, 'AbsTol', 1e-12);
            tc.verifyEqual(target.tether_rate, length_rate, 'AbsTol', 1e-14);
            tc.verifyEqual(target.pulsating_length, ell, 'AbsTol', 1e-15);
            tc.verifyEqual(target.direction, direction, 'AbsTol', 1e-14);
            tc.verifyEqual(target.pulsating_rate, ell_rate, 'AbsTol', 1e-14);
            tc.verifyEqual(target.desired_accel, expected, 'AbsTol', 1e-14);
        end

        function fixedAndPhysicalUnitsAgree(tc)
            % The same case in km and seconds and in nondimensional units (the
            % default ScenarioConfig Earth-Moon units): dimensional outputs rescale by
            % the unit factors, and the unitless pulsating length and direction match
            % exactly.
            relative = [0.0005; 0.0001; -0.0002; 0.01; -0.02; 0.03];
            [frame, reference] = physicalCase();
            config = coa.sim.ScenarioConfig();
            length_scale = config.length_scale;
            time_scale = config.time_scale;
            speed_scale = length_scale / time_scale;
            accel_scale = length_scale / time_scale^2;

            scaled_relative = [relative(1:3); relative(4:6) * time_scale];
            scaled_frame = struct('separation', frame.separation / length_scale, ...
                                  'separation_rate', ...
                                  frame.separation_rate / speed_scale);
            scaled_reference = struct('length', reference.length / length_scale, ...
                                      'rate', reference.rate / speed_scale, ...
                                      'acceleration', ...
                                      reference.acceleration / accel_scale, ...
                                      'stiffness', ...
                                      reference.stiffness * time_scale^2, ...
                                      'damping', reference.damping * time_scale);
            physical = coa.tether.radialTarget(relative, frame, reference);
            scaled = coa.tether.radialTarget(scaled_relative, scaled_frame, ...
                                             scaled_reference);

            tc.verifyEqual(physical.desired_accel, ...
                           scaled.desired_accel * accel_scale, 'RelTol', 1e-14);
            tc.verifyEqual(physical.tether_length, ...
                           scaled.tether_length * length_scale, 'RelTol', 1e-14);
            tc.verifyEqual(physical.tether_rate, ...
                           scaled.tether_rate * speed_scale, 'RelTol', 1e-14);
            tc.verifyEqual(physical.pulsating_length, scaled.pulsating_length, ...
                           'AbsTol', 0);
            tc.verifyEqual(physical.direction, scaled.direction, 'AbsTol', 0);
            tc.verifyEqual(physical.pulsating_rate * time_scale, ...
                           scaled.pulsating_rate, 'RelTol', 1e-14);
        end

        function matchesExistingRotatingSpringDamper(tc)
            % Mapped to dimensional rotating states, the radial acceleration plus
            % curvature from coa.tether.springDamperAccel in free space, an independent
            % implementation, must equal this target.
            % Relative velocity in 1/s, comparable to a 200 km tether's spin.
            relative = [0.0005; 0.0001; -0.0002; 2.5e-6 * [0.01; -0.02; 0.03]];
            [frame, reference] = physicalCase();
            reference.acceleration = 0;
            target = coa.tether.radialTarget(relative, frame, reference);
            position_1 = [20000; -10000; 15000];
            velocity_1 = [0.2; -0.1; 0.04];
            delta_position = frame.separation * relative(1:3);
            delta_velocity = frame.separation_rate * relative(1:3) + ...
                             frame.separation * relative(4:6);
            state_1 = [position_1; velocity_1];
            state_2 = [position_1 + delta_position; velocity_1 + delta_velocity];
            free_accel = @(~, ~) zeros(3, 1);
            tether_accel = @coa.tether.springDamperAccel;
            acceleration = tether_accel(0, state_1, state_2, 0.3, ...
                                        reference.length, reference.rate, ...
                                        reference.stiffness, reference.damping, ...
                                        free_accel);
            curvature = (dot(delta_velocity, delta_velocity) - ...
                         target.tether_rate^2) / target.tether_length;
            relative_accel = acceleration(4:6) - acceleration(1:3);
            actual = dot(target.direction, relative_accel) + curvature;

            tc.verifyEqual(actual, target.desired_accel, 'AbsTol', 1e-13);
        end

        function rejectsInvalidInputs(tc)
            % A zero relative position raises the Coincident error id, and each frame
            % and reference field keeps its own check.
            target = @coa.tether.radialTarget;
            [frame, reference] = physicalCase();
            coincident = [zeros(3, 1); ones(3, 1)];
            tc.verifyError(@() target(coincident, frame, reference), ...
                           'coa:tether:radialTarget:Coincident');

            relative = [1; 0; 0; 0; 0; 0];
            % Field, bad value, error id.
            bad_frame = {'separation', 0, 'MATLAB:validators:mustBePositive'
                         'separation', int32(400000), 'MATLAB:validators:mustBeA'
                         'separation', [1, 2], 'MATLAB:validators:mustBeScalarOrEmpty'
                         'separation_rate', NaN, 'MATLAB:validators:mustBeFinite'};
            for k = 1:size(bad_frame, 1)
                invalid = frame;
                invalid.(bad_frame{k, 1}) = bad_frame{k, 2};
                tc.verifyError(@() target(relative, invalid, reference), ...
                               bad_frame{k, 3});
            end
            bad_reference = {'length', 0, 'MATLAB:validators:mustBePositive'
                             'rate', [], 'MATLAB:validators:mustBeNonempty'
                             'acceleration', Inf, 'MATLAB:validators:mustBeFinite'
                             'stiffness', -1, 'MATLAB:validators:mustBeNonnegative'
                             'damping', -1, 'MATLAB:validators:mustBeNonnegative'};
            for k = 1:size(bad_reference, 1)
                invalid = reference;
                invalid.(bad_reference{k, 1}) = bad_reference{k, 2};
                tc.verifyError(@() target(relative, frame, invalid), ...
                               bad_reference{k, 3});
            end
        end

    end
end

function [frame, reference] = physicalCase()
    % A 200 km reference tether, slowly reeling in, at a 400000 km Earth-Moon
    % separation that grows at 0.1 km/s (km and s throughout).
    frame = struct('separation', 400000, 'separation_rate', 0.1);
    reference = struct('length', 200, 'rate', -0.02, 'acceleration', 2e-6, ...
                       'stiffness', 2e-5, 'damping', 0.01);
end
