% Copyright (c) 2026 Andrew Binder

classdef HomotopyDynamicsTest < matlab.unittest.TestCase
    % Tests eq:hh-dynamics and eq:hh-jacobian.
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'), fullfile(root, 'tests', 'support'), ...
                    fullfile(root, 'external', 'ephem_integrator', 'toolbox'), ...
                    fullfile(root, 'external', 'ephem_integrator', 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function endpointsAndEpsilonPartialMatchModels(tc)
            % epsilon 0 and 1 give the CR3BP and ephemeris models, and the blend is
            % linear in epsilon, also beyond 1.
            [parameters, ~, ~] = syntheticEphemerisInputs();
            time = 0.12;
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            frame = coa.frame.scales(time, parameters);
            force = parameters.force;
            mu = force.moon_gm / (force.earth_gm + force.moon_gm);
            cr3bp = [state(4:6); ...
                     coa.orbit.pulsatingCr3bp(state, mu, frame.rate, frame.rate_dot)];
            ephemeris = emframe.dynamics.pulsatingRotating(time, state, parameters);
            [blended, ~, partial] = ...
                coa.shooting.homotopyDynamics(time, state, 0.5, parameters);
            first = coa.shooting.homotopyDynamics(time, state, 0, parameters);
            last = coa.shooting.homotopyDynamics(time, state, 1, parameters);
            tc.verifyEqual(first, cr3bp, 'AbsTol', 1e-14);
            tc.verifyEqual(last, ephemeris, 'AbsTol', 1e-14);
            tc.verifyEqual(partial, ephemeris - cr3bp, 'AbsTol', 1e-14);
            tc.verifyEqual(blended, (cr3bp + ephemeris) / 2, 'AbsTol', 1e-14);
            extrapolated = coa.shooting.homotopyDynamics(time, state, 1.01, parameters);
            tc.verifyEqual(extrapolated, 1.01 * ephemeris - 0.01 * cr3bp, ...
                           'AbsTol', 1e-14);
        end

        function jacobianMatchesStateFiniteDifferences(tc)
            % The blended state Jacobian matches central differences of the derivative.
            [parameters, ~, ~] = syntheticEphemerisInputs();
            time = 0.12;
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            for epsilon = [0, 0.5, 1, 1.01]
                [flow, actual] = ...
                    coa.shooting.homotopyDynamics(time, state, epsilon, parameters);
                flow_only = ...
                    coa.shooting.homotopyDynamics(time, state, epsilon, parameters);
                tc.verifyEqual(flow_only, flow, 'AbsTol', 1e-14);
                numeric = zeros(6);
                for k = 1:6
                    delta = zeros(6, 1);
                    delta(k) = 1e-5;
                    plus = coa.shooting.homotopyDynamics(time, state + delta, ...
                                                         epsilon, parameters);
                    minus = coa.shooting.homotopyDynamics(time, state - delta, ...
                                                          epsilon, parameters);
                    numeric(:, k) = (plus - minus) / (2 * delta(k));
                end
                relative_error = norm(actual - numeric, 'fro') / norm(numeric, 'fro');
                tc.verifyLessThan(relative_error, 1e-8);
            end
        end

        function circularEndpointsAgree(tc)
            % On the circular fixture both models agree, so the epsilon partial
            % vanishes.
            [parameters, ~] = circularEphemerisInputs();
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            [cr3bp, ~, partial] = ...
                coa.shooting.homotopyDynamics(0.3, state, 0, parameters);
            ephemeris = coa.shooting.homotopyDynamics(0.3, state, 1, parameters);
            tc.verifyEqual(cr3bp, ephemeris, 'AbsTol', 1e-12);
            tc.verifyEqual(partial, zeros(6, 1), 'AbsTol', 1e-12);
        end

    end
end
