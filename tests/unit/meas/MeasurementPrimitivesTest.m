% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        MeasurementPrimitivesTest < matlab.unittest.TestCase
    % Tests for the coa.meas primitives angles, range, rangeRate, angularSize
    % and pnt (eq:measurement-angles, eq:measurement-range,
    % eq:measurement-range-rate, eq:measurement-angular-size,
    % eq:measurement-pnt, eq:pf-range-partials)

    methods (Test)

        function primitiveJacobiansMatchFiniteDifferences(tc)
            % The analytic Jacobians of angles, angularSize, range and rangeRate must
            % match central differences at a generic point; pnt's Jacobian is I.
            rho = [0.3; -0.4; 0.7];
            rho_2 = [-0.2; 0.8; 0.5];
            rho_dot = [0.1; 0.2; -0.3];

            [~, angles_jacobian] = coa.meas.angles(rho);
            angles_fd = centralDifferenceJacobian(@(x) coa.meas.angles(x), rho);

            tc.verifyEqual(angles_jacobian, angles_fd, ...
                           "AbsTol", 1e-7, "RelTol", 1e-7);

            [~, size_jacobian_1, size_jacobian_2] = ...
                coa.meas.angularSize(rho, rho_2);
            size_of_1 = @(x) coa.meas.angularSize(x, rho_2);
            size_of_2 = @(x) coa.meas.angularSize(rho, x);
            size_fd_1 = centralDifferenceJacobian(size_of_1, rho);
            size_fd_2 = centralDifferenceJacobian(size_of_2, rho_2);

            tc.verifyEqual(size_jacobian_1, size_fd_1, ...
                           "AbsTol", 1e-7, "RelTol", 1e-7);
            tc.verifyEqual(size_jacobian_2, size_fd_2, ...
                           "AbsTol", 1e-7, "RelTol", 1e-7);

            [~, range_jacobian] = coa.meas.range(rho);
            range_fd = centralDifferenceJacobian(@(x) coa.meas.range(x), rho);

            tc.verifyEqual(range_jacobian, range_fd, ...
                           "AbsTol", 1e-7, "RelTol", 1e-7);

            [~, rate_jacobian, rate_velocity_jacobian] = ...
                coa.meas.rangeRate(rho, rho_dot);
            rate_of_position = @(x) coa.meas.rangeRate(x, rho_dot);
            rate_of_velocity = @(x) coa.meas.rangeRate(rho, x);
            rate_fd = centralDifferenceJacobian(rate_of_position, rho);
            rate_velocity_fd = centralDifferenceJacobian(rate_of_velocity, rho_dot);

            tc.verifyEqual(rate_jacobian, rate_fd, ...
                           "AbsTol", 1e-7, "RelTol", 1e-7);
            tc.verifyEqual(rate_velocity_jacobian, rate_velocity_fd, ...
                           "AbsTol", 1e-7, "RelTol", 1e-7);

            [~, pnt_jacobian] = coa.meas.pnt(rho);

            tc.verifyEqual(pnt_jacobian, eye(3));
        end

        function primitiveValueOnlyCallsAllowJacobianSingularities(tc)
            % Value-only calls must work where Jacobians are singular: range 0 at the
            % origin, angular size 0 and pi for parallel and opposed vectors. The range
            % Jacobian at the origin and the angular-size one when parallel must error.
            tc.verifyEqual(coa.meas.range(zeros(3, 1)), 0);
            tc.verifyError(@() requestRangeJacobianAtOrigin(), ...
                           'coa:meas:range:Singular');

            tc.verifyEqual(coa.meas.angularSize([1; 0; 0], [2; 0; 0]), 0);
            tc.verifyEqual(coa.meas.angularSize([1; 0; 0], [-2; 0; 0]), pi);
            tc.verifyError(@() requestAngularSizeJacobianAtAlignment(), ...
                           'coa:meas:angularSize:Singular');
        end

    end
end

function requestRangeJacobianAtOrigin()
    % Request the range Jacobian where it is singular.
    [~, ~] = coa.meas.range(zeros(3, 1));
end

function requestAngularSizeJacobianAtAlignment()
    % Request the angular-size Jacobian for parallel vectors.
    [~, ~, ~] = coa.meas.angularSize([1; 0; 0], [2; 0; 0]);
end
