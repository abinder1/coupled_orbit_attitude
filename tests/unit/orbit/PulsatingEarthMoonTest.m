% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PulsatingEarthMoonTest < matlab.unittest.TestCase
    % Tests for coa.orbit.pulsatingEarthMoon (eq:pf-earth-moon-gravity,
    % eq:pf-earth-moon-acceleration, eq:pf-earth-moon-jacobian,
    % eq:pf-cr3bp-model-error)
    properties (Constant)
        state = [0.83; 0.02; 0.12; 0.01; 0.24; -0.03]
    end

    methods (Test)

        function matchesAnInertialPropagation(tc)
            % Newton's law in inertial axes, with the Earth and Moon moving on the
            % synthetic Moon path (changing distance, tilting plane), must give the same
            % arc as the pulsating model.
            parameters = testInputs.syntheticEphemerisInputs();
            moon = parameters.ephemeris.moon;
            end_time = 0.4;
            pulsating_rhs = @(t, x) ...
                [x(4:6); ...
                 coa.orbit.pulsatingEarthMoon(x, coa.frame.scales(t, parameters))];
            inertial_rhs = @(t, x) ...
                [x(4:6); newtonianGravity(x(1:3), moon(t), parameters.force)];
            to_inertial = @emframe.orbit.pulsatingToEmbInertial;

            tolerance = referenceOdeTolerance();
            ode_options = odeset('RelTol', tolerance, 'AbsTol', tolerance);
            pulsating = coa.util.integrateToEnd(pulsating_rhs, [0, end_time], ...
                                                tc.state, ode_options);
            inertial = coa.util.integrateToEnd(inertial_rhs, [0, end_time], ...
                                               to_inertial(tc.state, moon(0)), ...
                                               ode_options);

            % Both arcs carry integration errors of about the tolerance, which
            % growth along this short arc raises by less than 100.
            final_state = to_inertial(pulsating.y(:, end), moon(end_time));
            tc.verifyEqual(final_state, inertial.y(:, end), ...
                           'AbsTol', 100 * tolerance);
        end

        function equalsPulsatingCr3bpOnACircularOrbit(tc)
            % A Moon on a planar circle makes the CR3BP exact, so the acceleration and
            % Jacobians of the two models must agree.
            [parameters, mu] = testInputs.circularEphemerisInputs();
            frame = coa.frame.scales(0.3, parameters);
            [a, a_dp, a_dv] = coa.orbit.pulsatingEarthMoon(tc.state, frame);
            [expected, expected_dp, expected_dv] = ...
                coa.orbit.pulsatingCr3bp(tc.state, mu, frame.rate, frame.rate_dot);

            % Rounding of a few sums; the gravity gradient reaches a few units.
            rounding = 100 * eps;
            tc.verifyEqual(a, expected, 'AbsTol', rounding);
            tc.verifyEqual(a_dp, expected_dp, 'AbsTol', rounding);
            tc.verifyEqual(a_dv, expected_dv, 'AbsTol', rounding);
        end

        function differsFromPulsatingCr3bpAsDerived(tc)
            % With a changing separation and a tilting frame, the two models must
            % differ by exactly the terms of eq:pf-cr3bp-model-error.
            parameters = testInputs.syntheticEphemerisInputs();
            frame = coa.frame.scales(0.2, parameters);
            rho = tc.state(1:3);
            v = tc.state(4:6);
            omega = frame.angular_velocity;
            kepler_spin = [0; 0; frame.rate];
            stretch = frame.separation_rate / frame.separation;
            expected = stretch / 2 * v + 2 * cross(omega - kepler_spin, v) + ...
                       cross(omega, cross(omega, rho)) - ...
                       cross(kepler_spin, cross(kepler_spin, rho)) + ...
                       frame.separation_accel / frame.separation * rho + ...
                       cross(2 * stretch * omega + frame.angular_accel, rho);

            cr3bp = coa.orbit.pulsatingCr3bp(tc.state, frame.mu, frame.rate, ...
                                             frame.rate_dot);
            actual = cr3bp - coa.orbit.pulsatingEarthMoon(tc.state, frame);

            % Rounding of a few sums of terms up to a few units.
            tc.verifyEqual(actual, expected, 'AbsTol', 100 * eps);
        end

        function jacobiansMatchFiniteDifferences(tc)
            % With a changing separation and a tilting frame, the analytic partials
            % must match central differences of the acceleration.
            parameters = testInputs.syntheticEphemerisInputs();
            frame = coa.frame.scales(0.2, parameters);
            accel = @(x) coa.orbit.pulsatingEarthMoon(x, frame);
            [~, a_dp, a_dv] = accel(tc.state);
            verifyCentralDifferenceJacobian(tc, [a_dp, a_dv], accel, tc.state, ...
                                            "step", 1e-6);
        end

        function rejectsInvalidFrames(tc)
            % A nonpositive separation and a row-vector frame rate must be errors.
            [parameters, ~] = testInputs.circularEphemerisInputs();
            frame = coa.frame.scales(0, parameters);
            flipped = frame;
            flipped.separation = -1;
            tc.verifyError(@() coa.orbit.pulsatingEarthMoon(tc.state, flipped), ...
                           'MATLAB:validators:mustBePositive');
            row = frame;
            row.angular_velocity = frame.angular_velocity';
            tc.verifyError(@() coa.orbit.pulsatingEarthMoon(tc.state, row), ...
                           'MATLAB:incorrectSize');
        end

    end
end

function acceleration = newtonianGravity(position, relative, force)
    % Acceleration at an EMB-centered inertial position from the Earth and Moon,
    % placed on either side of the EMB by the Moon query relative = [r, v, ...].
    total_gm = force.earth_gm + force.moon_gm;
    to_earth = -force.moon_gm / total_gm * relative(:, 1) - position;
    to_moon = force.earth_gm / total_gm * relative(:, 1) - position;
    acceleration = force.earth_gm * to_earth / norm(to_earth)^3 + ...
                   force.moon_gm * to_moon / norm(to_moon)^3;
end
