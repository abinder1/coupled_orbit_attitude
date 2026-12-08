% Copyright (c) 2026 Andrew Binder

classdef ScalesTest < matlab.unittest.TestCase
    % Tests for coa.frame.scales (eq:pf-scaled-frame, eq:pf-kepler-rate)
    methods (TestMethodSetup)

        function addPaths(tc)
            % Put the toolbox and the shared fixtures on the path.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'), fullfile(root, 'tests', 'support'), ...
                    fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function matchesPulsatingFrameScalesAndMassRatio(tc)
            % The fields equal the Moon-query scales and the force-model mu.
            [parameters, mu] = circularEphemerisInputs();
            time = 0.3;
            frame = coa.frame.scales(time, parameters);
            relative = parameters.ephemeris.moon(time);
            force = parameters.force;
            [length, length_rate, length_accel, rate, rate_dot] = ...
                coa.frame.pulsatingFrameScales(relative(:, 1:3), ...
                                               force.earth_gm + force.moon_gm);
            tc.verifyEqual([frame.separation, frame.separation_rate, ...
                            frame.separation_accel, frame.rate, frame.rate_dot], ...
                           [length, length_rate, length_accel, rate, rate_dot]);
            tc.verifyEqual(frame.mu, mu, 'AbsTol', 1e-15);
        end

    end
end
