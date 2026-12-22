% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        ContinuityConstraintsTest < matlab.unittest.TestCase
    % Tests for coa.shooting.continuityConstraints (eq:hh-constraints,
    % eq:hh-constraint-jacobian).
    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function jacobianMatchesIndependentFiniteDifferences(tc)
            % Four uneven patches: c, Dc and dc/d_epsilon match plain ode113 constraints
            % and their central differences.
            [parameters, ~, ~] = testInputs.syntheticEphemerisInputs();
            base = testInputs.cislunarState();
            states = base + [0, 0.003, -0.002, 0.001; ...
                             0, 0.002, 0.001, -0.002; ...
                             0, -0.001, 0.002, 0.001; ...
                             0, 0.001, -0.002, 0.001; ...
                             0, -0.002, 0.001, 0.002; ...
                             0, 0.001, 0.001, -0.001];
            patches = struct('states', states, 'durations', [0.02, 0.021, 0.019], ...
                             'epochs', [0.12, 0.14, 0.161, 0.18], ...
                             'start_time', 0.12);
            variables = coa.shooting.packVariables(patches);
            epsilon = 0.5;
            problem = struct('template', patches, 'parameters', parameters);
            [constraints, jacobian, partial] = ...
                coa.shooting.continuityConstraints(variables, epsilon, problem);
            tc.verifyTrue(issparse(jacobian));
            % 7 rows per segment for 3 segments; 8 * 4 - 2 variables.
            tc.verifySize(jacobian, [21, 30]);
            tc.verifyEqual(constraints, stateOnlyConstraints(variables, epsilon, ...
                                                             patches, parameters), ...
                           'AbsTol', 1e-11);
            step = 1e-5;
            of_variables = @(v) stateOnlyConstraints(v, epsilon, patches, parameters);
            numeric = centralDifferenceJacobian(of_variables, variables, "step", step);
            of_epsilon = @(e) stateOnlyConstraints(variables, e, patches, parameters);
            numeric_epsilon = centralDifferenceJacobian(of_epsilon, epsilon, ...
                                                        "step", step);
            tc.verifyLessThan(norm(full(jacobian) - numeric, 'fro'), 1e-7);
            tc.verifyLessThan(norm(partial - numeric_epsilon), 1e-7);
            tc.verifyEqual(partial(7:7:end), zeros(3, 1));
        end

    end
end

function constraints = stateOnlyConstraints(variables, epsilon, template, parameters)
    % Reference constraints from state-only ode113 runs, independent of
    % propagateSegment.
    patches = coa.shooting.unpackVariables(variables, template);
    count = size(patches.states, 2);
    constraints = zeros(7 * (count - 1), 1);
    options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
    rhs = @(time, state) ...
        coa.shooting.homotopyDynamics(time, state, epsilon, parameters);
    for k = 1:count - 1
        start_time = patches.epochs(k);
        end_time = start_time + patches.durations(k);
        solution = ode113(rhs, [start_time, end_time], patches.states(:, k), options);
        rows = 7 * (k - 1) + (1:6);
        constraints(rows) = solution.y(:, end) - patches.states(:, k + 1);
        constraints(7 * k) = end_time - patches.epochs(k + 1);
    end
end
