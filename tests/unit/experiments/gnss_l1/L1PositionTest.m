% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        L1PositionTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.l1Position (experiments/gnss_l1): the Newton
    % root of the collinear-point quintic, checked against an independent
    % root of the CR3BP x-acceleration (fzero) at the Earth-Moon and the
    % Sun-Earth mass ratios.

    properties (Constant)
        % fzero stops within a few eps of x near 0.84, and Newton within
        % 4 eps of gamma near 0.15: 1e-14 is both with margin.
        position_tolerance = 1e-14
        % Sun-Earth+Moon mass ratio, a far smaller one than Earth-Moon.
        sun_earth_mu = 3.040423e-6
    end

    methods (Test)

        function matchesTheCr3bpEquilibrium(tc)
            % The quintic's L1 is where the CR3BP x-acceleration vanishes.
            mu = coa.orbit.jplMassRatio();
            halo = haloInputs.equilibrium(mu);
            tc.verifyEqual(gnssL1Support.l1Position(mu), halo(1), ...
                           'AbsTol', tc.position_tolerance);
        end

        function matchesTheCr3bpEquilibriumForSunEarth(tc)
            % A mass ratio 4000 times smaller puts L1 about 0.01 from the
            % smaller body; fzero brackets it within a factor of 3 of the
            % Hill estimate.
            mu = tc.sun_earth_mu;
            hill = (mu / 3)^(1 / 3);
            bracket = 1 - mu - [3 * hill, hill / 3];
            x_l1 = fzero(@(x) L1PositionTest.xAcceleration(x, mu), bracket);
            tc.verifyEqual(gnssL1Support.l1Position(mu), x_l1, ...
                           'AbsTol', tc.position_tolerance);
        end

    end

    methods (Static)

        function value = xAcceleration(x, mu)
            % x-acceleration of a particle at rest at x on the x-axis.
            acceleration = coa.orbit.cr3bp([x; 0; 0; 0; 0; 0], mu);
            value = acceleration(1);
        end

    end
end
