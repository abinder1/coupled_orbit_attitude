% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        CorrectBorderedTest < matlab.unittest.TestCase
    % Tests for coa.shooting.internal.correctBordered (eq:hh-arclength,
    % eq:hh-step-control): each way the bordered corrector returns, pinned
    % on small toy residuals.

    properties (Constant)
        % Tolerance for the pinned golden values of the parabola case.
        golden_tolerance = 1e-13
    end

    methods (Test)

        function convergesWithAdaptiveRatios(tc)
            % The parabola z^2 = epsilon converges in two steps with both ratios set.
            out = correctParabola(correctorOptions('adaptive'));

            tc.verifyEqual(out.reason, '');
            tc.verifyEqual(out.iteration, 2);
            tc.verifyEqual(out.corrected, ...
                           [1.0439487620748522; 1.0898290178375634], ...
                           'AbsTol', tc.golden_tolerance);
            tc.verifyEqual(out.tangent, ...
                           [0.43196177253475559; 0.90189191540263403], ...
                           'AbsTol', tc.golden_tolerance);
            tc.verifyLessThan(out.residual_norm, 1e-11);
            tc.verifyEqual(out.stats.iterations, 2);
            tc.verifyEqual(out.stats.omega, 0.00029836435490520404, ...
                           'RelTol', 1e-8);
            tc.verifyEqual(out.stats.contraction, 0.00029845340266872655, ...
                           'RelTol', 1e-8);
            tc.verifyEqual(out.stats.diagnostic, "");
        end

        function fixedModeSkipsRatios(tc)
            % Fixed step control reaches the same point and leaves both ratios NaN.
            out = correctParabola(correctorOptions('fixed'));

            tc.verifyEqual(out.reason, '');
            tc.verifyEqual(out.iteration, 2);
            tc.verifyEqual(out.corrected, ...
                           [1.0439487620748522; 1.0898290178375634], ...
                           'AbsTol', tc.golden_tolerance);
            tc.verifyEqual(out.stats.omega, NaN);
            tc.verifyEqual(out.stats.contraction, NaN);
        end

        function stopsAtMaximumIterations(tc)
            % One allowed corrector step is not enough for the parabola.
            options = correctorOptions('adaptive');
            options.max_corrector_iterations = 1;
            out = correctParabola(options);

            tc.verifyEqual(out.reason, 'maximum corrector iterations reached');
            tc.verifyEqual(out.iteration, 1);
            tc.verifyEqual(out.stats.iterations, 1);
            tc.verifyEmpty(out.tangent);
        end

        function stopsWhenContractionExceedsThreshold(tc)
            % A tiny max_contraction rejects the step after the second iteration.
            options = correctorOptions('adaptive');
            options.max_contraction = 1e-12;
            out = correctParabola(options);

            tc.verifyEqual(out.reason, 'contraction threshold exceeded');
            tc.verifyEqual(out.iteration, 2);
            tc.verifyEqual(out.stats.contraction, 0.00029845340266872655, ...
                           'RelTol', 1e-8);
            tc.verifyEmpty(out.tangent);
        end

        function reportsUnavailableRatios(tc)
            % When the metric sees only epsilon, which the arclength row fixes,
            % both ratios have a zero denominator and are reported unavailable.
            % z^2 = 4 does not depend on epsilon.
            evaluate_fn = @(z, ~) deal(z^2 - 4, sparse(2 * z), 0);
            previous = [3; 0];
            out = correct(evaluate_fn, previous, [0; 1], [0; 1], 0, ...
                          correctorOptions('adaptive'));

            tc.verifyEqual(out.reason, '');
            tc.verifyEqual(out.corrected, [2; 0], 'AbsTol', 1e-12);
            tc.verifyEqual(out.stats.diagnostic, ...
                           "contraction ratio unavailable; progress ratio unavailable");
        end

        function stopsOnIllConditionedSystem(tc)
            % A residual with zero derivatives makes the bordered matrix singular.
            evaluate_fn = @(~, ~) deal(1, sparse(0), 0);
            out = correct(evaluate_fn, [0; 0], [0; 1], [1; 1], 0, ...
                          correctorOptions('adaptive'));

            tc.verifyEqual(out.reason, ...
                           'singular or ill-conditioned bordered Jacobian');
            tc.verifyEqual(out.iteration, 0);
            tc.verifyEqual(out.corrected, [0; 0]);
        end

        function stopsOnNonfiniteCorrection(tc)
            % A NaN residual with a regular Jacobian gives a NaN Newton step.
            evaluate_fn = @(~, ~) deal(NaN, sparse(1), 0);
            out = correct(evaluate_fn, [0; 0], [0; 1], [1; 1], 0, ...
                          correctorOptions('adaptive'));

            tc.verifyEqual(out.reason, 'nonfinite bordered correction');
            tc.verifyEqual(out.iteration, 0);
        end

        function stopsOnNonfiniteCorrectedPoint(tc)
            % A finite step of realmax from realmax overflows the corrected point.
            evaluate_fn = @(~, ~) deal(-realmax, sparse(1), 0);
            out = correct(evaluate_fn, [realmax; 0], [0; 1], [1; 1], 0, ...
                          correctorOptions('fixed'));

            tc.verifyEqual(out.reason, 'nonfinite corrected point');
            tc.verifyEqual(out.stats.iterations, 1);
        end

        function stopsOnZeroTangentMetric(tc)
            % A metric of [1; -1] (never used by pseudoArclength) gives the new
            % tangent [1; 1] zero metric norm, which is the only way to reach this
            % guard from a converged point.
            evaluate_fn = @(z, epsilon) deal(z - epsilon, sparse(1), -1);
            out = correct(evaluate_fn, [0; 0], [1; 0], [1; -1], 0, ...
                          correctorOptions('adaptive'));

            tc.verifyEqual(out.reason, 'zero or nonfinite tangent metric');
            tc.verifyEqual(out.iteration, 0);
        end

    end
end

function options = correctorOptions(step_control)
    % pseudoArclength's default corrector settings with the given step control.
    options = struct('step_control', step_control, ...
                     'max_corrector_iterations', 6, ...
                     'residual_tolerance', 1e-11, ...
                     'step_tolerance', 1e-10, ...
                     'max_contraction', 0.5);
end

function out = correctParabola(options)
    % Correct a 0.1 step along z^2 = epsilon from (1, 1).
    evaluate_fn = @(z, epsilon) deal(z^2 - epsilon, sparse(2 * z), -1);
    tangent = [0.5; 1] / norm([0.5; 1]);
    out = correct(evaluate_fn, [1; 1], tangent, [1; 1], 0.1, options);
end

function out = correct(evaluate_fn, previous, old_tangent, metric, step, options)
    % Call correctBordered from previous + step * old_tangent; collect every output.
    prediction = struct('previous', previous, 'old_tangent', old_tangent, ...
                        'step', step, 'predicted', previous + step * old_tangent);
    result = coa.shooting.internal.correctBordered(evaluate_fn, prediction, ...
                                                   metric, options);
    out = struct('corrected', result.corrected, 'tangent', result.tangent, ...
                 'iteration', result.iterations, ...
                 'residual_norm', result.residual_norm, 'reason', result.reason, ...
                 'stats', result.stats);
end
