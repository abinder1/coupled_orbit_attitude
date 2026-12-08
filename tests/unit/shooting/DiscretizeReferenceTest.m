% Copyright (c) 2026 Andrew Binder

classdef DiscretizeReferenceTest < matlab.unittest.TestCase
    % Tests eq:hh-reference.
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

        function circularReferenceMatchesCr3bpAndContinuity(tc)
            % On the circular fixture the patches match a plain CR3BP propagation and
            % satisfy the epsilon = 0 constraints.
            [parameters, mu] = circularEphemerisInputs();
            config = coa.sim.ScenarioConfig();
            [halo, period] = coa.orbit.correctHalo(config.halo_state, 2.78261469, mu);
            start_time = 0.3;
            discretize = @coa.shooting.discretizeReference;
            patches = discretize(halo, period, 1, 4, start_time, parameters);
            tc.verifySize(patches.states, [6, 5]);
            tc.verifySize(patches.epochs, [1, 5]);
            tc.verifyEqual(patches.start_time, start_time);
            tc.verifyGreaterThan(min(diff(patches.epochs)), 0);
            tc.verifyEqual(patches.durations, diff(patches.epochs));
            tc.verifyEqual(patches.kepler_times(end), period, 'AbsTol', 1e-10);

            rhs = @(~, state) [state(4:6); coa.orbit.cr3bp(state, mu)];
            ode_options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
            solution = ode113(rhs, [0, max(patches.kepler_times)], halo, ode_options);
            expected = deval(solution, patches.kepler_times);
            tc.verifyLessThan(max(abs(patches.states - expected), [], 'all'), 1e-10);
            variables = coa.shooting.packVariables(patches);
            constraints = coa.shooting.continuityConstraints(variables, 0, ...
                                                             patches, parameters);
            tc.verifyLessThan(norm(constraints, Inf), 1e-10);
        end

        function syntheticReferenceMaintainsContinuity(tc)
            % On the synthetic ephemeris the first velocity is rate-scaled and the
            % patches stay continuous.
            [parameters, ~, ~] = syntheticEphemerisInputs();
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            discretize = @coa.shooting.discretizeReference;
            patches = discretize(state, 0.08, 1, 3, 0.12, parameters);
            frame = coa.frame.scales(patches.start_time, parameters);
            tc.verifyEqual(patches.states(4:6, 1), frame.rate * state(4:6), ...
                           'AbsTol', 1e-14);
            tc.verifyEqual(patches.kepler_times(end), 0.08, 'AbsTol', 1e-10);
            variables = coa.shooting.packVariables(patches);
            constraints = coa.shooting.continuityConstraints(variables, 0, ...
                                                             patches, parameters);
            tc.verifyLessThan(norm(constraints, Inf), 1e-10);
        end

        function extendsIntegrationWhenKeplerRateDecreases(tc)
            % A slowing Kepler rate (tau = log(1 + t)) forces extra integration passes
            % before the target.
            [parameters, mu] = circularEphemerisInputs();
            parameters.ephemeris.moon = @expandingMoon;
            parameters.ephemeris.body_state = @(id, time) expandingBody(id, time, mu);
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            patches = coa.shooting.discretizeReference(state, 1, 1, 3, 0, parameters);
            tc.verifyEqual(patches.epochs(end), exp(1) - 1, 'AbsTol', 1e-9);
            tc.verifyEqual(patches.kepler_times(end), 1, 'AbsTol', 1e-10);
            tc.verifyEqual(patches.kepler_times, log(1 + patches.epochs), ...
                           'AbsTol', 1e-10);
        end

    end
end

function relative = expandingMoon(time)
    % Moon on a spiral with r = (1 + t)^(2/3), so the Kepler rate is 1 / (1 + t).
    radial = [cos(time); sin(time); 0];
    transverse = [-sin(time); cos(time); 0];
    radius = (1 + time)^(2 / 3);
    radius_dot = (2 / 3) * (1 + time)^(-1 / 3);
    radius_ddot = (-2 / 9) * (1 + time)^(-4 / 3);
    radius_jerk = (8 / 27) * (1 + time)^(-7 / 3);
    relative = [radius * radial, ...
                radius_dot * radial + radius * transverse, ...
                (radius_ddot - radius) * radial + 2 * radius_dot * transverse, ...
                (radius_jerk - 3 * radius_dot) * radial + ...
                (3 * radius_ddot - radius) * transverse];
end

function state = expandingBody(id, time, mu)
    % Barycentric [r; v] of the Earth (399) or Moon (301) for expandingMoon.
    relative = expandingMoon(time);
    if id == 399
        weight = -mu;
    elseif id == 301
        weight = 1 - mu;
    else
        error('DiscretizeReferenceTest:UnknownBody', 'Unexpected body ID: %d.', id);
    end
    state = reshape(weight * relative(:, 1:2), 6, 1);
end
