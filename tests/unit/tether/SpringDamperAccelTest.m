% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        SpringDamperAccelTest < matlab.unittest.TestCase
    % Tests for coa.tether.springDamperAccel (eq:sd-radial-accel)

    properties (TestParameter)
        eta = {0.1, 0.5, 0.9}
    end

    methods (Test)

        function rejectsInvalidReference(tc)
            % Each bad field of the reference struct fails its own check.
            [x1, x2, fn] = defaultInputs();
            accel = @coa.tether.springDamperAccel;
            % Field, bad value, error id.
            invalid = {'length', -1, 'MATLAB:validators:mustBePositive'
                       'rate', NaN, 'MATLAB:validators:mustBeFinite'
                       'acceleration', Inf, 'MATLAB:validators:mustBeFinite'
                       'stiffness', -1, 'MATLAB:validators:mustBeNonnegative'
                       'stiffness', "a", 'MATLAB:validators:mustBeA'
                       'stiffness', [1; 2], 'MATLAB:validators:mustBeScalarOrEmpty'
                       'damping', -1, 'MATLAB:validators:mustBeNonnegative'
                       'damping', NaN, 'MATLAB:validators:mustBeFinite'
                       'damping', [], 'MATLAB:validators:mustBeNonempty'};
            for k = 1:size(invalid, 1)
                reference = coa.tether.linearReference(0, 1, 0, 1, 1);
                reference.(invalid{k, 1}) = invalid{k, 2};
                tc.verifyError(@() accel(0, x1, x2, 0.4, reference, fn), ...
                               invalid{k, 3});
            end
            incomplete = rmfield(coa.tether.linearReference(0, 1, 0, 1, 1), 'damping');
            tc.verifyError(@() accel(0, x1, x2, 0.4, incomplete, fn), ...
                           'MATLAB:nonExistentField');
        end

        function rejectsInvalidEta(tc)
            % A mass fraction above 1 must raise an error.
            [x1, x2, fn] = defaultInputs();
            reference = coa.tether.linearReference(0, 1, 0, 1, 1);
            accel = @coa.tether.springDamperAccel;

            tc.verifyError(@() accel(0, x1, x2, 1.5, reference, fn), ...
                           'MATLAB:validators:mustBeLessThanOrEqual');
        end

        function appliesReferenceAcceleration(tc)
            % On the reference length and rate with no gains, the length accelerates
            % exactly as the reference asks.
            reference = coa.tether.linearReference(0, 1, 0, 0, 0);
            reference.acceleration = 0.7;
            a = coa.tether.springDamperAccel(0, zeros(6, 1), [1; zeros(5, 1)], 0.5, ...
                                             reference, @freeSpace);
            tc.verifyEqual(a(4) - a(1), 0.7, 'AbsTol', 1e-12);
        end

        function matchesRigidConstraintWhenOnReference(tc, eta)
            % Zero gains, correct length, rate and spin: the rigid constraint.
            [x1, x2] = spinningPair(2, 0.7, 0.4);
            fn = @(~, x) -x(1:3);
            reference = coa.tether.linearReference(0, 2, 0, 0, 0);
            expected = rigidConstraintAccel(x1, x2, eta, fn);
            actual = coa.tether.springDamperAccel(0, x1, x2, eta, reference, fn);
            tc.verifyEqual(actual, expected, 'AbsTol', 1e-12);
        end

        function conservesMassWeightedAcceleration(tc, eta)
            % The tether force is internal: on a stretched, moving pair the
            % mass-weighted sum (1 - eta) a1 + eta a2 must equal the same sum of the
            % free accelerations.
            [x1, x2, fn] = defaultInputs();
            x2(1:3) = x2(1:3) * 1.1;
            reference = coa.tether.linearReference(0.3, 0.5, 0.01, 3, 2);
            a = coa.tether.springDamperAccel(0.3, x1, x2, eta, reference, fn);
            free = [fn(0.3, x1); fn(0.3, x2)];

            tc.verifyEqual((1 - eta) * a(1:3) + eta * a(4:6), ...
                           (1 - eta) * free(1:3) + eta * free(4:6), ...
                           'AbsTol', 1e-12);
        end

        function stretchedTetherPullsMassesTogether(tc)
            % Free space, length 1.2 against reference 1, stiffness 4, no damping: the
            % masses accelerate toward each other with relative acceleration -4 * 0.2.
            x1 = [0; 0; 0; 0; 0; 0];
            x2 = [1.2; 0; 0; 0; 0; 0];
            reference = coa.tether.linearReference(0, 1, 0, 4, 0);
            a = coa.tether.springDamperAccel(0, x1, x2, 0.5, reference, @freeSpace);
            tc.verifyGreaterThan(a(1), 0);
            tc.verifyLessThan(a(4), 0);
            tc.verifyEqual(a(4) - a(1), -4 * 0.2, 'AbsTol', 1e-12);
        end

        function returnsTensionAlongLineOfSight(tc)
            % The same stretched pair with a Jacobian-returning callback: the fourth
            % output is the tension k * (L - L0) = 0.8, and the relative acceleration
            % is minus it.
            x1 = zeros(6, 1);
            x2 = [1.2; 0; 0; 0; 0; 0];
            fn = @freeSpaceWithJacobians;
            reference = coa.tether.linearReference(0, 1, 0, 4, 0);
            [a, ~, ~, tension] = coa.tether.springDamperAccel(0, x1, x2, 0.5, ...
                                                              reference, fn);
            tc.verifyEqual(tension, 4 * 0.2, 'AbsTol', 1e-12);
            tc.verifyEqual(a(4) - a(1), -tension, 'AbsTol', 1e-12);
        end

        function dampsRadialVelocityError(tc)
            % On the reference length but separating at 0.3, with damping 5 and no
            % stiffness: the relative acceleration is the damping law's -5 * 0.3.
            x1 = zeros(6, 1);
            x2 = [1; 0; 0; 0.3; 0; 0];
            reference = coa.tether.linearReference(0, 1, 0, 0, 5);
            a = coa.tether.springDamperAccel(0, x1, x2, 0.5, reference, @freeSpace);
            tc.verifyEqual(a(4) - a(1), -5 * 0.3, 'AbsTol', 1e-12);
        end

        function convergesToReferenceLengthWhileSpinning(tc)
            % Free space, 5 percent stretched and spinning, critically damped.
            length_0 = 2;
            [x1, x2] = spinningPair(1.05 * length_0, 0.7, 0.5);
            rhs = @(t, x) derivative(t, x, length_0, 0, 9, 6);
            [~, y] = ode45(rhs, [0, 12], [x1; x2], integratorOptions());
            final_length = norm(y(end, 7:9) - y(end, 1:3));

            tc.verifyEqual(final_length, length_0, 'AbsTol', 1e-6);
        end

        function tracksRampingReferenceLength(tc)
            % Starting on the reference ramp, the length error stays near zero.
            length_0 = 2;
            length_dot = 0.1;
            [x1, x2] = spinningPair(length_0, 0.7, 0.5);
            x1(4) = x1(4) - 0.5 * length_dot;
            x2(4) = x2(4) + 0.5 * length_dot;
            rhs = @(t, x) derivative(t, x, length_0, length_dot, 9, 6);
            [t, y] = ode45(rhs, [0, 5], [x1; x2], integratorOptions());
            lengths = vecnorm(y(:, 7:9) - y(:, 1:3), 2, 2);

            tc.verifyEqual(lengths, length_0 + length_dot * t, 'AbsTol', 1e-6);
        end

        function jacobiansMatchFiniteDifferences(tc, eta)
            % Off-constraint state, nonzero gains, and the full CR3BP field.
            [x1, x2, fn] = jacobianInputs();
            args = {eta, coa.tether.linearReference(0.2, 0.1, 1e-3, 3, 4), fn};
            [~, da_dp, da_dv] = coa.tether.springDamperAccel(0.2, x1, x2, ...
                                                             args{:});
            [numeric_dp, numeric_dv, tolerance] = ...
                finiteDifferenceJacobians(x1, x2, args);

            tc.verifyEqual(da_dp, numeric_dp, 'AbsTol', tolerance);
            tc.verifyEqual(da_dv, numeric_dv, 'AbsTol', tolerance);
        end

        function jacobiansMatchFiniteDifferencesWithZeroGains(tc)
            % Zero stiffness and damping (pure length constraint), off-constraint state
            % in the CR3BP field: analytic Jacobians must match central differences.
            [x1, x2, fn] = jacobianInputs();
            args = {0.4, coa.tether.linearReference(0.2, 0.1, 1e-3, 0, 0), fn};
            [~, da_dp, da_dv] = coa.tether.springDamperAccel(0.2, x1, x2, ...
                                                             args{:});
            [numeric_dp, numeric_dv, tolerance] = ...
                finiteDifferenceJacobians(x1, x2, args);

            tc.verifyEqual(da_dp, numeric_dp, 'AbsTol', tolerance);
            tc.verifyEqual(da_dv, numeric_dv, 'AbsTol', tolerance);
        end

    end
end

function [x1, x2, fn] = jacobianInputs()
    % States and a CR3BP callback for the Jacobian checks.
    x1 = testInputs.cislunarState();
    x2 = [0.67; 0.04; 0.17; 0.03; 0.2; 0.02];
    fn = @(~, x) coa.orbit.cr3bp(x, coa.orbit.jplMassRatio());
end

function [da_dp, da_dv, tolerance] = finiteDifferenceJacobians(x1, x2, args)
    % Central differences of the stacked acceleration with respect to
    % [p1; p2] and [v1; v2], and their centralDifferenceTolerance.
    accel = @(x) stackedAccel(x, args);
    step = 1e-6;
    numeric = centralDifferenceJacobian(accel, [x1; x2], "step", step);
    tolerance = centralDifferenceTolerance(accel, [x1; x2], "step", step);
    % x is ordered [p1; v1; p2; v2].
    da_dp = numeric(:, [1:3, 7:9]);
    da_dv = numeric(:, [4:6, 10:12]);
end

function a = stackedAccel(x, args)
    % Accelerations for packed [x1; x2], for finite differences.
    a = coa.tether.springDamperAccel(0.2, x(1:6), x(7:12), args{:});
end

function a = freeSpace(~, ~)
    % Zero free acceleration without Jacobians.
    a = zeros(3, 1);
end

function [a, da_dp, da_dv] = freeSpaceWithJacobians(~, ~)
    % Zero free acceleration with zero Jacobians.
    a = zeros(3, 1);
    da_dp = zeros(3);
    da_dv = zeros(3);
end

function [x1, x2] = spinningPair(tether_length, spin, eta)
    % Masses on the x axis about their center of mass, spinning about z.
    x1 = [-eta * tether_length; 0; 0; 0; -eta * tether_length * spin; 0];
    x2 = [(1 - eta) * tether_length; 0; 0; 0; (1 - eta) * tether_length * spin; 0];
end

function dxdt = derivative(t, x, length_0, length_dot, stiffness, damping)
    % Free-space dynamics of the packed state [x1; x2].
    reference = coa.tether.linearReference(t, length_0, length_dot, ...
                                           stiffness, damping);
    a = coa.tether.springDamperAccel(t, x(1:6), x(7:12), 0.5, reference, @freeSpace);
    dxdt = [x(4:6); a(1:3); x(10:12); a(4:6)];
end

function options = integratorOptions()
    % Tight ode45 tolerances shared by the propagation tests.
    options = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);
end

function [x1, x2, fn] = defaultInputs()
    % Shared fixtures for these tests.
    x1 = [0.3; 0.2; 0.1; 0.01; -0.03; 0.04];
    x2 = [0.35; 0.1; 0.15; -0.02; 0.05; 0.0];
    fn = @(~, x) -x(1:3);
end

function a = rigidConstraintAccel(x1, x2, eta, fn)
    % Fixed-length constraint accelerations from the 7x7 system of
    % docs/derivations/lagrangian_based.tex, Sec. 2.3 (zero length rate).
    d = x2(1:3) - x1(1:3);
    d_dot = x2(4:6) - x1(4:6);
    A = [(1 - eta) * eye(3), zeros(3), 2 * d; ...
         zeros(3), eta * eye(3), -2 * d; ...
         -2 * d', 2 * d', 0];
    rhs = [(1 - eta) * fn(0, x1); eta * fn(0, x2); -2 * (d_dot' * d_dot)];
    solution = A \ rhs;
    a = solution(1:6);
end
