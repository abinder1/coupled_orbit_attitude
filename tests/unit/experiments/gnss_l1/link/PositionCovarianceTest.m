% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PositionCovarianceTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.link.positionCovariance (experiments/gnss_l1):
    % a regular-tetrahedron geometry worked by hand (with the inflation
    % factor), rotation of the axes, and no fix below four satellites.

    properties (Constant)
        % positionCovariance's assumptions, restated as the oracle: 10 m
        % ranges inflated by a 2.0 ns time offset in quadrature.
        sigma_range_m = 10
        inflation = 1 + (299792458 * 2.0e-9 / 10)^2
        % Satellites 20,000 km from the receiver along the test directions.
        distance_km = 20000
        % A 4x4 solve of entries near 1 and a product with 100 m^2:
        % rounding near 1e-13 m^2, so 1e-10 m^2 is rounding with margin.
        covariance_tolerance_m2 = 1e-10
    end

    methods (Test)

        function tetrahedronGivesThreeQuartersSigmaSquared(tc)
            % Lines of sight to the corners of a regular tetrahedron sum to
            % zero and give sum(u u') = (4/3) I, so H'H = diag(4/3 I, 4)
            % and the position block is (3/4) k sigma^2 I.
            directions = [1, 1, -1, -1; 1, -1, 1, -1; 1, -1, -1, 1] / sqrt(3);
            fix = tc.covarianceFor(directions, eye(3));
            expected_m2 = 0.75 * tc.inflation * tc.sigma_range_m^2 * eye(3);
            tc.verifyEqual(fix.covariance_m2, expected_m2, ...
                           'AbsTol', tc.covariance_tolerance_m2);
            tc.verifyEqual(fix.satellite_count, 4);
            % c times 2.0 ns is 0.5996 m, so k is 1.0036 to four places.
            k = fix.covariance_m2(1, 1) / (0.75 * tc.sigma_range_m^2);
            tc.verifyEqual(round(k, 4), 1.0036);
        end

        function rotatedAxesRotateTheCovariance(tc)
            % Five uneven directions give an uneven P; with rotating axes R
            % the same satellites give R' P R.
            directions = [1, 0.2, -0.3, 0.1, 0.6; 0.1, 1, 0.4, -0.8, 0.5; ...
                          0.3, -0.1, 1, 0.2, -0.7];
            directions = directions ./ vecnorm(directions);
            turn = 0.6;
            axes = [cos(turn), -sin(turn), 0; sin(turn), cos(turn), 0; 0, 0, 1] * ...
                   [1, 0, 0; 0, cos(2 * turn), -sin(2 * turn); ...
                    0, sin(2 * turn), cos(2 * turn)];
            in_j2000_axes = tc.covarianceFor(directions, eye(3)).covariance_m2;
            in_rotating = tc.covarianceFor(directions, axes).covariance_m2;
            tc.verifyEqual(in_rotating, axes.' * in_j2000_axes * axes, ...
                           'AbsTol', tc.covariance_tolerance_m2);
        end

        function threeSatellitesGiveNoFix(tc)
            % Four unknowns need four ranges; an untracked fourth leaves NaN.
            directions = [1, 1, -1, -1; 1, -1, 1, -1; 1, -1, -1, 1] / sqrt(3);
            fix = tc.covarianceFor(directions, eye(3), [true, true, true, false]);
            tc.verifyTrue(all(isnan(fix.covariance_m2), 'all'));
            tc.verifyEqual(fix.satellite_count, 3);
        end

    end

    methods

        function fix = covarianceFor(tc, directions, axes, is_trackable)
            % One sample: a receiver away from Earth's center, satellites
            % along the unit directions (3-by-N), and the given rotating axes.
            arguments
                tc
                directions (3, :) double
                axes (3, 3) double
                is_trackable (1, :) logical = true(1, size(directions, 2))
            end
            receiver.receiver_km = [330000; 1000; -2000];
            receiver.rotating_axes = axes;
            positions_km = receiver.receiver_km + tc.distance_km * directions;
            satellites_km = reshape(positions_km, 3, 1, []);
            fix = gnssL1Support.link.positionCovariance(receiver, satellites_km, ...
                                                        is_trackable);
        end

    end
end
