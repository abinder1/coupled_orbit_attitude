% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        KktResidualTest < matlab.unittest.TestCase
    % Tests for coa.shooting.kktResidual (eq:hh-kkt) and its Gauss-Newton
    % approximations.
    properties (Constant)
        % Fixes the random linear problem, so a failure repeats.
        seed = 19
    end

    methods (Test)

        function referenceSatisfiesKkt(tc)
            % The discretized reference with zero multipliers is a KKT point, and the
            % KKT matrix has the [W, Dc'; Dc, 0] form.
            [parameters, ~] = testInputs.circularEphemerisInputs();
            state = testInputs.cislunarState();
            patches = coa.shooting.discretizeReference(state, 0.08, 1, 3, 0, ...
                                                       parameters);
            reference = coa.shooting.packVariables(patches);
            count = numel(reference);
            % Seven continuity rows (six state, one epoch) per segment.
            constraint_count = 7 * (size(patches.states, 2) - 1);
            weights = speye(count);
            problem = struct('reference', reference, 'weights', weights, ...
                             'template', patches, 'parameters', parameters, ...
                             'options', struct());
            unknowns = [reference; zeros(constraint_count, 1)];
            [residual, jacobian, partial, info] = ...
                coa.shooting.kktResidual(unknowns, 0, problem);
            [constraints, dc, dc_depsilon] = ...
                coa.shooting.continuityConstraints(reference, 0, problem);
            tc.verifyLessThan(norm(residual, Inf), 1e-10);
            tc.verifyTrue(issparse(jacobian));
            tc.verifySize(jacobian, (count + constraint_count) * [1, 1]);
            tc.verifyEqual(jacobian, [weights, dc.'; ...
                                      dc, sparse(constraint_count, constraint_count)]);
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
            residual_of = @(e) coa.shooting.kktResidual(unknowns, e, problem);
            step = 1e-6;
            numerical = centralDifferenceJacobian(residual_of, epsilon, "step", step);
            omitted = [slope.' * multipliers; zeros(2, 1)];
            tolerance = centralDifferenceTolerance(residual_of, epsilon, "step", step);
            tc.verifyEqual(numerical - partial, omitted, 'AbsTol', tolerance);
            displacement = variables - problem.reference;
            tc.verifyEqual(info.cost, 0.5 * displacement.' * problem.weights * ...
                           displacement, 'AbsTol', 1e-14);
        end

        function linearProblemMatchesWeightedProjection(tc)
            % With linear constraints, Newton on the KKT system gives the closed-form
            % weighted projection.
            stream = RandStream("mt19937ar", "Seed", tc.seed);
            matrix = randn(stream, 2, 5);
            reference = randn(stream, 5, 1);
            target = randn(stream, 2, 1);
            diagonal = 1 + rand(stream, 5, 1);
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
            [parameters, ~] = testInputs.circularEphemerisInputs();
            state = testInputs.cislunarState();
            patches = coa.shooting.discretizeReference(state, 0.08, 1, 3, 0, ...
                                                       parameters);
            reference = coa.shooting.packVariables(patches);
            count = numel(reference);
            weights = spdiags([ones(24, 1); zeros(3, 1); 1e-3 * ones(3, 1)], ...
                              0, count, count);
            problem = struct('reference', reference, 'weights', weights, ...
                             'template', patches, 'parameters', parameters, ...
                             'options', struct());
            % One zero multiplier per continuity row, seven per segment.
            initial = [reference + 1e-5 * sin((1:count).'); ...
                       zeros(7 * (size(patches.states, 2) - 1), 1)];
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
                     'weights', spdiags(diagonal, 0, count, count));
    system = struct('matrix', matrix, 'slope', slope, 'target', target);
    problem.constraint_fn = @(x, epsilon, ~) linearConstraint(x, epsilon, system);
end

function [constraints, jacobian, partial] = linearConstraint(x, epsilon, system)
    % constraint_fn for linearProblem, with the continuityConstraints outputs:
    % (system.matrix + epsilon system.slope) x - system.target, its Jacobian in
    % x and its partial in epsilon.
    jacobian = system.matrix + epsilon * system.slope;
    constraints = jacobian * x - system.target;
    partial = system.slope * x;
end
