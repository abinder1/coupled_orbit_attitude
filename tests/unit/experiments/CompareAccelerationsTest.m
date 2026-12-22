% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        CompareAccelerationsTest < matlab.unittest.TestCase
    % Tests for tetherFilterSupport.compareAccelerations.
    methods (Test)

        function comparesAccelerationsAtTruthStates(tc)
            % In m/s^2, the ephemeris values must equal the rotating RHS, and the
            % filter-model values Newton's law for the Earth and Moon written without
            % pulsating coordinates; columns 4 and 5 must be the mass-weighted mean
            % and the difference.
            import tetherFilterSupport.*

            % Three nearby states on a synthetic ephemeris.
            [parameters, config, times, states] = comparisonInputs();
            result = compareAccelerations(config, parameters, times, states);

            scale = 1000 * config.length_scale / config.time_scale^2;
            eta = config.mass_2_fraction;
            force = parameters.force;
            mu = force.moon_gm / (force.earth_gm + force.moon_gm);

            tc.verifySize(result.ephemeris_free, [3, 5, 3]);
            tc.verifySize(result.model_free, [3, 5, 3]);
            tc.verifyEqual(result.time_seconds, times * config.time_scale);
            tc.verifyEqual(result.mu, mu);

            for k = 1:numel(times)
                x = states(:, k);
                relative = parameters.ephemeris.moon(times(k));

                for body = 1:3
                    % Ephemeris: the rotating RHS directly.
                    body_state = x(coa.util.bodyRows(body));
                    free = emframe.dynamics.embRotating(times(k), body_state, ...
                                                        parameters);
                    tc.verifyEqual(result.ephemeris_free(:, body, k), ...
                                   free(4:6) * scale, 'AbsTol', 1e-15);

                    % Filter model: a few sums of terms of order one.
                    expected = rotatingEarthMoonAcceleration(body_state, relative, ...
                                                             force);
                    tc.verifyEqual(result.model_free(:, body, k), ...
                                   expected * scale, 'AbsTol', 100 * eps * scale);
                end

                % Center-of-mass and relative groups.
                for field = ["ephemeris_free", "model_free"]
                    acceleration = result.(field);

                    tc.verifyEqual(acceleration(:, 4, k), ...
                                   (1 - eta) * acceleration(:, 1, k) + ...
                                   eta * acceleration(:, 2, k), 'AbsTol', 1e-15);
                    tc.verifyEqual(acceleration(:, 5, k), ...
                                   acceleration(:, 2, k) - acceleration(:, 1, k), ...
                                   'AbsTol', 1e-15);
                end
            end
        end

        function rejectsTimeAndStateCountMismatch(tc)
            % Two states for three times must raise the SampleCount error.
            import tetherFilterSupport.*
            [parameters, config, times, states] = comparisonInputs();

            compare = @() compareAccelerations(config, parameters, times, ...
                                               states(:, 1:2));
            tc.verifyError(compare, ...
                           'tetherFilterSupport:compareAccelerations:SampleCount');
        end

    end
end

function [parameters, config, times, states] = comparisonInputs()
    % Three nearby states on a synthetic ephemeris, with Earth-Moon scales.
    [parameters, config, state] = testInputs.syntheticEphemerisInputs();
    times = [0, 0.12, 0.3];
    states = [state, state + (1:18)' * 1e-4, state - (1:18)' * 1e-4];
end

function acceleration = rotatingEarthMoonAcceleration(body_state, relative, force)
    % Earth-Moon acceleration of one rotating body state, without pulsating
    % coordinates: Newton's law in inertial axes, then the Coriolis, Euler and
    % centrifugal terms of the turning axes.
    [axes, omega, omega_dot] = emframe.orbit.earthMoonFrameKinematics(relative);
    [position, velocity] = coa.util.splitState(body_state);
    gravity = axes' * earthMoonGravity(axes * position, relative, force);
    acceleration = gravity - 2 * cross(omega, velocity) - ...
                   cross(omega_dot, position) - ...
                   cross(omega, cross(omega, position));
end
