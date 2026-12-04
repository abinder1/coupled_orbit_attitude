% Copyright (c) 2026 Andrew Binder

classdef CompareAccelerationsTest < matlab.unittest.TestCase
    % Tests for tetherFilterDemoSupport.compareAccelerations.
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            addpath(fullfile(root, 'experiments', 'tether_filter'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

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

    end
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
