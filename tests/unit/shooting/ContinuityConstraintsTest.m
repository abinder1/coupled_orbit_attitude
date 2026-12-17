% Copyright (c) 2026 Andrew Binder

classdef ContinuityConstraintsTest < matlab.unittest.TestCase
    % Tests eq:hh-constraints and eq:hh-constraint-jacobian.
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

    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function jacobianMatchesIndependentFiniteDifferences(tc)
            % Four uneven patches: c, Dc and dc/d_epsilon match plain ode113 constraints
            % and their central differences.
            [parameters, ~, ~] = syntheticEphemerisInputs();
            base = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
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
            tc.verifySize(jacobian, [21, 30]);
            tc.verifyEqual(constraints, stateOnlyConstraints(variables, epsilon, ...
                                                             patches, parameters), ...
                           'AbsTol', 1e-11);
            numeric = zeros(size(jacobian));
            step = 1e-5;
            for k = 1:numel(variables)
                delta = zeros(size(variables));
                delta(k) = step;
                plus = stateOnlyConstraints(variables + delta, epsilon, ...
                                            patches, parameters);
                minus = stateOnlyConstraints(variables - delta, epsilon, ...
                                             patches, parameters);
                numeric(:, k) = (plus - minus) / (2 * step);
            end
            plus = stateOnlyConstraints(variables, epsilon + step, patches, parameters);
            minus = stateOnlyConstraints(variables, epsilon - step, ...
                                         patches, parameters);
            numeric_epsilon = (plus - minus) / (2 * step);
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
