% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        MassRatioTest < matlab.unittest.TestCase
    % Tests for coa.orbit.massRatioFromGm (eq:pf-kepler-rate) and
    % coa.orbit.jplMassRatio

    methods (Test)

        function matchesHandWorkedRatio(tc)
            % A Moon one third of the Earth's GM holds a quarter of the total.
            force = struct('earth_gm', 3, 'moon_gm', 1);

            tc.verifyEqual(coa.orbit.massRatioFromGm(force), 0.25, 'AbsTol', 1e-15);
        end

        function matchesDe440EarthMoonRatio(tc)
            % DE440's Earth/Moon mass ratio EMRAT gives mu = 1 / (1 + EMRAT).
            earth_moon_ratio = 81.3005682214972154;
            force = struct('earth_gm', earth_moon_ratio, 'moon_gm', 1);

            tc.verifyEqual(coa.orbit.massRatioFromGm(force), ...
                           1 / (1 + earth_moon_ratio), 'RelTol', 1e-14);
        end

        function publishedRatioAgreesWithDe440(tc)
            % JPL's published ratio and DE440's EMRAT are independent sources
            % that agree to seven significant digits.
            force = struct('earth_gm', 81.3005682214972154, 'moon_gm', 1);
            de440 = coa.orbit.massRatioFromGm(force);

            tc.verifyEqual(coa.orbit.jplMassRatio(), de440, 'RelTol', 2e-7);
        end

    end
end
