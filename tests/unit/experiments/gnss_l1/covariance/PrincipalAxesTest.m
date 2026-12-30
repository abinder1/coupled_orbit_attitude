% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PrincipalAxesTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.covariance.principalAxes (experiments/gnss_l1):
    % semi-axes and major-axis tilt of a covariance built from known axes,
    % and samples with no fix.

    properties (Constant)
        % Eigenvalues near 1e8 m^2 solved in double precision: semi-axes
        % agree to about 1e-12 relative, angles to about 1e-6 deg.
        relative_tolerance = 1e-10
        angle_tolerance_deg = 1e-6
    end

    methods (Test)

        function tiltedNeedleGivesItsAxesAndAngle(tc)
            % A needle 10 km x 200 m x 100 m, turned 3 deg off x about z:
            % the semi-axes come back largest first and the tilt is 3 deg.
            tilt_deg = 3;
            turn = [cosd(tilt_deg), -sind(tilt_deg), 0; ...
                    sind(tilt_deg), cosd(tilt_deg), 0; 0, 0, 1];
            semi_axes_m = [10000; 200; 100];
            covariance_m2 = turn * diag(semi_axes_m.^2) * turn.';
            principal = gnssL1Support.covariance.principalAxes(covariance_m2);
            tc.verifyEqual(principal.semi_axes_m, semi_axes_m, ...
                           'RelTol', tc.relative_tolerance);
            tc.verifyEqual(principal.major_angle_deg, tilt_deg, ...
                           'AbsTol', tc.angle_tolerance_deg);
            tc.verifyEqual(abs(principal.major_axis.' * turn(:, 1)), 1, ...
                           'AbsTol', tc.relative_tolerance);
        end

        function axisAcrossTheLineGivesNinetyDegrees(tc)
            % The largest error along z is perpendicular to the Earth line.
            principal = gnssL1Support.covariance.principalAxes(diag([1, 4, 9]));
            tc.verifyEqual(principal.semi_axes_m, [3; 2; 1], ...
                           'RelTol', tc.relative_tolerance);
            tc.verifyEqual(principal.major_angle_deg, 90, ...
                           'AbsTol', tc.angle_tolerance_deg);
        end

        function noFixStaysNaN(tc)
            % A NaN sample between two fixes stays NaN in every output.
            covariance_m2 = cat(3, eye(3), nan(3), 4 * eye(3));
            principal = gnssL1Support.covariance.principalAxes(covariance_m2);
            tc.verifyEqual(isnan(principal.semi_axes_m), ...
                           repmat([false, true, false], 3, 1));
            tc.verifyEqual(isnan(principal.major_angle_deg), [false, true, false]);
            tc.verifyEqual(principal.semi_axes_m(:, 3), [2; 2; 2], ...
                           'RelTol', tc.relative_tolerance);
        end

    end
end
