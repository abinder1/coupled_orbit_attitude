% Copyright (c) 2026 Andrew Binder

classdef KktResidualTest < matlab.unittest.TestCase
    % Tests eq:hh-kkt and its Gauss-Newton approximations.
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

        function referenceSatisfiesKkt(tc)
            % The discretized reference with zero multipliers is a KKT point, and the
            % KKT matrix has the [W, Dc'; Dc, 0] form.
            [parameters, ~] = circularEphemerisInputs();
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            patches = coa.shooting.discretizeReference(state, 0.08, 1, 3, 0, ...
                                                       parameters);
            reference = coa.shooting.packVariables(patches);
            count = numel(reference);
            weights = speye(count);
            problem = struct('reference', reference, 'weights', weights, ...
                             'template', patches, 'parameters', parameters, ...
                             'options', struct());
            unknowns = [reference; zeros(21, 1)];
            [residual, jacobian, partial, info] = ...
                coa.shooting.kktResidual(unknowns, 0, problem);
            [constraints, dc, dc_depsilon] = ...
                coa.shooting.continuityConstraints(reference, 0, patches, parameters);
            tc.verifyLessThan(norm(residual, Inf), 1e-10);
            tc.verifyTrue(issparse(jacobian));
            tc.verifySize(jacobian, [count + 21, count + 21]);
            tc.verifyEqual(jacobian, [weights, dc.'; dc, sparse(21, 21)]);
            tc.verifyEqual(partial, [zeros(count, 1); dc_depsilon]);
            tc.verifyEqual(info.cost, 0);
            tc.verifyEqual(info.stationarity_norm, 0);
            tc.verifyEqual(info.constraint_norm, norm(constraints, Inf));
        end

        function epsilonDerivativeIsGaussNewtonApproximation(tc)
            % d_epsilon omits only the Dc_epsilon' * lambda term, as the Gauss-Newton
            % derivation says.
            matrix = [1, 2, -1; -2, 1, 0.5];
            slope = [0.3, -0.5, 0.4; 0.2, 0.1, -0.6];
            problem = linearProblem(matrix, slope, [0.2; -0.3], [0.1; -0.2; 0.3], ...
                                    [2; 3; 4]);
            variables = [0.4; -0.7; 0.2];
            multipliers = [0.8; -0.5];
            unknowns = [variables; multipliers];
            epsilon = 0.4;
            [~, jacobian, partial, info] = ...
                coa.shooting.kktResidual(unknowns, epsilon, problem);
            dc = matrix + epsilon * slope;
            tc.verifyEqual(jacobian, [problem.weights, sparse(dc.'); ...
                                      sparse(dc), sparse(2, 2)]);
            tc.verifyEqual(partial, [zeros(3, 1); slope * variables], 'AbsTol', 1e-14);
            step = 1e-6;
            plus = coa.shooting.kktResidual(unknowns, epsilon + step, problem);
            minus = coa.shooting.kktResidual(unknowns, epsilon - step, problem);
            numerical = (plus - minus) / (2 * step);
            omitted = [slope.' * multipliers; zeros(2, 1)];
            tc.verifyEqual(numerical - partial, omitted, 'AbsTol', 1e-9);
            displacement = variables - problem.reference;
            tc.verifyEqual(info.cost, 0.5 * displacement.' * problem.weights * ...
                           displacement, 'AbsTol', 1e-14);
        end

        function linearProblemMatchesWeightedProjection(tc)
            % With linear constraints, Newton on the KKT system gives the closed-form
            % weighted projection.
            original_rng = rng;
            tc.addTeardown(@rng, original_rng);
            rng(19);
            matrix = randn(2, 5);
            reference = randn(5, 1);
            target = randn(2, 1);
            diagonal = 1 + rand(5, 1);
            problem = linearProblem(matrix, zeros(2, 5), target, reference, diagonal);
            expected = reference - problem.weights \ matrix.' * ...
                       ((matrix * (problem.weights \ matrix.')) \ ...
                        (matrix * reference - target));
            initial = [reference; zeros(2, 1)];
            residual_fn = @(z, epsilon) coa.shooting.kktResidual(z, epsilon, problem);
            [corrected, info] = coa.shooting.newtonCorrect(residual_fn, initial, 0);
            tc.verifyTrue(info.converged);
            tc.verifyEqual(corrected(1:5), expected, 'AbsTol', 1e-12);
            tc.verifyLessThan(norm(matrix * corrected(1:5) - target, Inf), 1e-12);
            tc.verifyLessThan(info.final_residual, 1e-11);
        end

        function perturbedReferenceIsCorrected(tc)
            % A perturbed circular reference corrects back to a KKT point near the
            % reference.
            [parameters, ~] = circularEphemerisInputs();
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            patches = coa.shooting.discretizeReference(state, 0.08, 1, 3, 0, ...
                                                       parameters);
            reference = coa.shooting.packVariables(patches);
            count = numel(reference);
            weights = spdiags([ones(24, 1); zeros(3, 1); 1e-3 * ones(3, 1)], ...
                              0, count, count);
            problem = struct('reference', reference, 'weights', weights, ...
                             'template', patches, 'parameters', parameters, ...
                             'options', struct());
            initial = [reference + 1e-5 * sin((1:count).'); zeros(21, 1)];
            residual_fn = @(z, epsilon) coa.shooting.kktResidual(z, epsilon, problem);
            [corrected, info] = coa.shooting.newtonCorrect(residual_fn, initial, 0);
            [~, ~, ~, final] = residual_fn(corrected, 0);
            tc.verifyTrue(info.converged, info.reason);
            tc.verifyLessThan(final.constraint_norm, 1e-11);
            tc.verifyLessThan(final.stationarity_norm, 1e-11);
            tc.verifyLessThan(norm(corrected(1:count) - reference, Inf), 1e-8);
        end

    end
end

function problem = linearProblem(matrix, slope, target, reference, diagonal)
    % KKT problem with the linear constraint (A + epsilon B) x = target.
    count = numel(diagonal);
    problem = struct('reference', reference, ...
                     'weights', spdiags(diagonal, 0, count, count), ...
                     'template', struct(), 'parameters', struct(), 'options', struct());
    problem.constraint_fn = @(x, epsilon, template, parameters, options) ...
        linearConstraint(x, epsilon, matrix, slope, target);
end

function [constraints, jacobian, partial] = linearConstraint(x, epsilon, matrix, ...
                                                             slope, target)
    % constraint_fn for linearProblem, with the continuityConstraints signature.
    jacobian = matrix + epsilon * slope;
    constraints = jacobian * x - target;
    partial = slope * x;
end
