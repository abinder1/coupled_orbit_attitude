% Copyright (c) 2026 Andrew Binder

classdef NewtonCorrectTest < matlab.unittest.TestCase
    % Tests eq:hh-newton and the line search.
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function nonlinearToyConvergesQuadratically(tc)
            % From a nearby start the residual history shrinks quadratically to the
            % root.
            [solution, info] = coa.shooting.newtonCorrect(@nonlinearToy, [1; 1], 0);
            tc.verifyTrue(info.converged);
            tc.verifyEqual(solution, sqrt([2; 3]), 'AbsTol', 1e-12);
            history = info.residual_history;
            tc.verifySize(history, [info.iterations + 1, 1]);
            tc.verifyLessThan(history(3:4), 0.6 * history(2:3).^2);
            tc.verifyLessThan(info.final_residual, 1e-11);
            tc.verifyLessThan(info.step_norm, 1e-10);
        end

        function backtrackingReducesResidual(tc)
            % From a far start the line search keeps every accepted residual non-
            % increasing.
            [solution, info] = coa.shooting.newtonCorrect(@nonlinearToy, [0.1; 0.1], 0);
            tc.verifyTrue(info.converged);
            tc.verifyEqual(solution, sqrt([2; 3]), 'AbsTol', 1e-12);
            tc.verifyLessThanOrEqual(diff(info.residual_history), ...
                                     zeros(info.iterations, 1));
        end

        function nonconvergentProblemReportsFailure(tc)
            % A residual with no descent direction exhausts the halvings and reports
            % failure.
            [solution, info] = coa.shooting.newtonCorrect(@noDescentToy, 0, 0);
            tc.verifyFalse(info.converged);
            tc.verifyEqual(solution, 0);
            tc.verifyEqual(info.iterations, 0);
            tc.verifyEqual(info.reason, 'line search failed after 10 halvings');
            tc.verifyEqual(info.final_residual, 1);
        end

        function requiresBothConvergenceCriteria(tc)
            % A small residual with a large step is not reported as converged.
            [~, info] = coa.shooting.newtonCorrect(@nonlinearToy, [1.4; 1.7], 0, ...
                                                   'residual_tolerance', 1, ...
                                                   'step_tolerance', 1e-12, ...
                                                   'max_iterations', 1);
            tc.verifyFalse(info.converged);
            tc.verifyLessThan(info.final_residual, 1);
            tc.verifyGreaterThan(info.step_norm, 1e-12);
            tc.verifyEqual(info.reason, 'maximum iterations reached');
        end

        function singularJacobianDoesNotReportConvergence(tc)
            % A singular Jacobian stops the iteration with its own reason.
            [~, info] = coa.shooting.newtonCorrect(@singularToy, [0; 0], 0);
            tc.verifyFalse(info.converged);
            tc.verifyEqual(info.reason, 'singular or ill-conditioned Newton Jacobian');
        end

        function preservesRandomStream(tc)
            % The condest check leaves the global random stream unchanged.
            before = rng;
            coa.shooting.newtonCorrect(@nonlinearToy, [1; 1], 0);
            tc.verifyEqual(rng, before);
        end

    end
end

function [residual, jacobian] = nonlinearToy(x, ~)
    % x.^2 = [2; 3], root sqrt([2; 3]).
    residual = x.^2 - [2; 3];
    jacobian = spdiags(2 * x, 0, 2, 2);
end

function [residual, jacobian] = noDescentToy(x, ~)
    % 1 + x^2 > 0 everywhere, with a wrong Jacobian that gives no descent.
    residual = 1 + x.^2;
    jacobian = 1;
end

function [residual, jacobian] = singularToy(x, ~)
    % Second residual row is identically zero, so the Jacobian is singular.
    residual = [x(1); 0];
    jacobian = sparse([1, 0; 0, 0]);
end
