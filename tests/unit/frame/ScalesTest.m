% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ScalesTest < matlab.unittest.TestCase
    % Tests for coa.frame.scales (eq:pf-scaled-frame, eq:pf-frame-angular-velocity,
    % eq:pf-kepler-rate)
    methods (Test)

        function matchesPulsatingFrameScalesAndMassRatio(tc)
            % The fields equal the Moon-query scales and the force-model mu.
            [parameters, mu] = testInputs.circularEphemerisInputs();
            time = 0.3;
            frame = coa.frame.scales(time, parameters);
            relative = parameters.ephemeris.moon(time);
            force = parameters.force;
            [separation, separation_rate, separation_accel, rate, rate_dot] = ...
                coa.frame.pulsatingFrameScales(relative(:, 1:3), ...
                                               force.earth_gm + force.moon_gm);
            tc.verifyEqual([frame.separation, frame.separation_rate, ...
                            frame.separation_accel, frame.rate, frame.rate_dot], ...
                           [separation, separation_rate, separation_accel, ...
                            rate, rate_dot]);
            tc.verifyEqual(frame.mu, mu, 'AbsTol', 1e-15);
        end

        function frameRotationMatchesTheAxesDerivatives(tc)
            % The angular velocity must be the one that turns the Earth-Moon axes C,
            % [omega]x = C' * dC/dt, and angular_accel its derivative. The synthetic
            % Moon's orbit plane tilts, so omega has an x component too.
            parameters = testInputs.syntheticEphemerisInputs();
            time = 0.2;
            step = 1e-4;
            frame = coa.frame.scales(time, parameters);
            skew_rate = axesAt(time, parameters)' * ...
                        (axesAt(time + step, parameters) - ...
                         axesAt(time - step, parameters)) / (2 * step);
            before = coa.frame.scales(time - step, parameters);
            after = coa.frame.scales(time + step, parameters);
            omega_rate = (after.angular_velocity - before.angular_velocity) / ...
                         (2 * step);

            % Rates and their derivatives are of order one here, so a central
            % difference is good to a few step^2; ten covers the higher rates.
            truncation = 10 * step^2;
            tc.verifyEqual(coa.util.skew(frame.angular_velocity), skew_rate, ...
                           'AbsTol', truncation);
            tc.verifyEqual(frame.angular_accel, omega_rate, 'AbsTol', truncation);

            % The x components are far above the tolerance, so they are checked.
            tc.verifyGreaterThan(abs(frame.angular_velocity(1)), 100 * truncation);
            tc.verifyGreaterThan(abs(frame.angular_accel(1)), 100 * truncation);
        end

    end
end

function axes = axesAt(time, parameters)
    % Rotating-to-inertial Earth-Moon axes at a solver time.
    axes = emframe.orbit.earthMoonFrameKinematics(parameters.ephemeris.moon(time));
end
