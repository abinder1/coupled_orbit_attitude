% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        DiscretizeReferenceTest < matlab.unittest.TestCase
    % Tests for coa.shooting.discretizeReference (eq:hh-reference).
    methods (Test)

        function referenceFollowsTheHomotopyWithoutTheEphemeris(tc)
            % The reference has its own rate function; it must stay the epsilon = 0
            % end of the dynamics that the shooting constraints use.
            parameters = testInputs.syntheticEphemerisInputs();
            state = testInputs.cislunarState();
            time = 0.12;
            rate = coa.shooting.referenceRate(time, [state; 0], parameters);
            expected = coa.shooting.homotopyRhs(time, state, 0, parameters);
            % The same sums in the same order, but for one blend by 1 - 0.
            tc.verifyEqual(rate(1:6), expected, 'AbsTol', 10 * eps(norm(expected)));
            frame = coa.frame.scales(time, parameters);
            tc.verifyEqual(rate(7), frame.rate);
        end

        function circularReferenceMatchesCr3bpAndContinuity(tc)
            % On the circular fixture the patches match a plain CR3BP propagation and
            % satisfy the epsilon = 0 constraints.
            [parameters, mu] = testInputs.circularEphemerisInputs();
            config = coa.sim.ScenarioConfig();
            [halo, period] = coa.orbit.correctHalo(config.halo_state, ...
                                                   config.halo_period, mu);
            start_time = 0.3;
            discretize = @coa.shooting.discretizeReference;
            patches = discretize(halo, period, 1, 4, start_time, parameters);
            tc.verifySize(patches.states, [6, 5]);
            tc.verifySize(patches.epochs, [1, 5]);
            tc.verifyEqual(patches.start_time, start_time);
            tc.verifyGreaterThan(min(diff(patches.epochs)), 0);
            tc.verifyEqual(patches.durations, diff(patches.epochs));
            tc.verifyEqual(patches.kepler_times(end), period, 'AbsTol', 1e-10);

            solution = cr3bpReferenceSolution(halo, mu, max(patches.kepler_times));
            expected = deval(solution, patches.kepler_times);
            tc.verifyLessThan(max(abs(patches.states - expected), [], 'all'), 1e-10);
            variables = coa.shooting.packVariables(patches);
            problem = struct('template', patches, 'parameters', parameters);
            constraints = coa.shooting.continuityConstraints(variables, 0, problem);
            tc.verifyLessThan(norm(constraints, Inf), 1e-10);
        end

        function syntheticReferenceMaintainsContinuity(tc)
            % On the synthetic ephemeris the first velocity is rate-scaled and the
            % patches stay continuous.
            [parameters, ~, ~] = testInputs.syntheticEphemerisInputs();
            state = testInputs.cislunarState();
            discretize = @coa.shooting.discretizeReference;
            patches = discretize(state, 0.08, 1, 3, 0.12, parameters);
            frame = coa.frame.scales(patches.start_time, parameters);
            tc.verifyEqual(patches.states(4:6, 1), frame.rate * state(4:6), ...
                           'AbsTol', 1e-14);
            tc.verifyEqual(patches.kepler_times(end), 0.08, 'AbsTol', 1e-10);
            variables = coa.shooting.packVariables(patches);
            problem = struct('template', patches, 'parameters', parameters);
            constraints = coa.shooting.continuityConstraints(variables, 0, problem);
            tc.verifyLessThan(norm(constraints, Inf), 1e-10);
        end

        function extendsIntegrationWhenKeplerRateDecreases(tc)
            % A slowing Kepler rate (tau = log(1 + t)) forces extra integration passes
            % before the target.
            [parameters, mu] = testInputs.circularEphemerisInputs();
            parameters.ephemeris.moon = @expandingMoon;
            parameters.ephemeris.body_state = @(id, time) ...
                testInputs.barycentricBodyState(id, expandingMoon(time), mu);
            state = testInputs.cislunarState();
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
