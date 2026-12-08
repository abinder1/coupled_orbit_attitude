% Copyright (c) 2026 Andrew Binder

classdef EphemerisHaloSupportTest < matlab.unittest.TestCase
    % Tests the experiments/ephemeris_halo support package.
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'), fullfile(root, 'tests', 'support'), ...
                    fullfile(root, 'experiments', 'ephemeris_halo'), ...
                    fullfile(root, 'external', 'ephem_integrator', 'toolbox'), ...
                    fullfile(root, 'external', 'ephem_integrator', 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function propagateMatchesShootingSegment(tc)
            % The demo propagator reaches the end and agrees with propagateSegment.
            [parameters, ~, ~] = syntheticEphemerisInputs();
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
            solution = ephemerisHaloSupport.propagate([0.1, 0.3], state, 0.5, ...
                                                      parameters, options);
            segment = coa.shooting.propagateSegment(0.1, 0.2, state, 0.5, parameters);
            tc.verifyEqual(solution.x(end), 0.3);
            tc.verifyEqual(solution.y(:, end), segment.final_state, 'AbsTol', 1e-9);
        end

    end
end
