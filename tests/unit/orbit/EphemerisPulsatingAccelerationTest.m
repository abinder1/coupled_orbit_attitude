% Copyright (c) 2026 Andrew Binder

classdef EphemerisPulsatingAccelerationTest < matlab.unittest.TestCase
    % Tests for coa.orbit.ephemerisPulsatingAcceleration
    % (eq:pf-rotating-ephemeris-acceleration)
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            addpath(fullfile(root, 'tests', 'support'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function pulsatingAccelerationMatchesRotatingDerivative(tc)
            % Check that pulsating acceleration matches rotating derivative.
            import coa.frame.pulsatingFrameScales
            import coa.orbit.ephemerisPulsatingAcceleration

            [parameters, ~, ~] = syntheticEphemerisInputs();
            force = parameters.force;
            total_gm = force.earth_gm + force.moon_gm;
            pulsating = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            to_rotating = @emframe.orbit.pulsatingToRotating;
            to_pulsating_accel = @emframe.orbit.rotatingToPulsatingAcceleration;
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
                [length, length_rate, length_accel] = ...
                    pulsatingFrameScales(relative(:, 1:3), total_gm);
                rotating = to_rotating(pulsating, length, length_rate);
                derivative = emframe.dynamics.embRotating(time, rotating, parameters);
                expected = to_pulsating_accel(derivative(4:6), pulsating, length, ...
                                              length_rate, length_accel);
                actual = ephemerisPulsatingAcceleration(time, pulsating, parameters);
                time_scale = parameters.force.scales.time;
                physical_state = [pulsating(1:3); pulsating(4:6) / time_scale];
                physical = ephemerisPulsatingAcceleration(time * time_scale, ...
                                                          physical_state, ...
                                                          physical_parameters);

                tc.verifyGreaterThan(abs(length_rate), 1e-8);
                tc.verifyEqual(actual, expected, 'RelTol', 1e-12, 'AbsTol', 1e-12);
                tc.verifyEqual(physical * time_scale^2, actual, ...
                               'RelTol', 1e-12, 'AbsTol', 1e-12);
            end
        end

        function circularEphemerisAccelerationMatchesPulsatingCr3bp(tc)
            % A circular two-body Moon makes the Kepler rate constant, so the
            % truth is the CR3BP in Kepler-scaled time.
            import coa.orbit.ephemerisPulsatingAcceleration

            fixture = refinementPointwiseInputs();
            force = emframe.makeForceModel(fixture.constants, ...
                                           [399, 301], false);
            total_gm = force.earth_gm + force.moon_gm;
            mu = force.moon_gm / total_gm;
            radius = 384400;
            rate = sqrt(total_gm / radius^3);
            ephemeris = struct('moon', @(t) circularMoon(t, radius, rate), ...
                               'emb', @(~) zeros(3, 3), ...
                               'body_state', @(id, t) circularBody(id, t, radius, ...
                                                                   rate, mu));
            parameters = struct('force', force, 'ephemeris', ephemeris);
            states = [0.6, 0.8; 0.1, -0.2; 0.12, 0.05; ...
                      rate * [0.02, -0.03; 0.24, 0.1; 0.01, -0.04]];
            for time = [0, 50000, 100000]
                for k = 1:size(states, 2)
                    actual = ephemerisPulsatingAcceleration(time, states(:, k), ...
                                                            parameters);
                    expected = coa.orbit.pulsatingCr3bp(states(:, k), mu, rate, 0);

                    tc.verifyEqual(actual / rate^2, expected / rate^2, ...
                                   'RelTol', 1e-12, 'AbsTol', 1e-12);
                end
            end
        end

    end
end

function relative = circularMoon(time, radius, rate)
    % Earth-to-Moon state on a circular orbit: position, velocity, acceleration and jerk
    % columns.
    radial = [cos(rate * time); sin(rate * time); 0];
    transverse = [-sin(rate * time); cos(rate * time); 0];
    relative = radius * [radial, rate * transverse, -rate^2 * radial, ...
                         -rate^3 * transverse];
end

function state = circularBody(id, time, radius, rate, mu)
    % Barycentric state of the Earth (399) or Moon (301) for circularMoon with mass
    % fraction mu.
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
