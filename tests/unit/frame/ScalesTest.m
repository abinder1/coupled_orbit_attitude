% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ScalesTest < matlab.unittest.TestCase
    % Tests for coa.frame.scales (eq:pf-scaled-frame, eq:pf-kepler-rate)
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

    end
end
