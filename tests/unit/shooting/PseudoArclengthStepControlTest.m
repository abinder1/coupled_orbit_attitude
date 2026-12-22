% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PseudoArclengthStepControlTest < matlab.unittest.TestCase
    % Tests for the step control of coa.shooting.pseudoArclength and
    % coa.shooting.internal.adaptiveStepFactor (eq:hh-step-control): adaptive
    % step growth, contraction and angle rejection, the minimum step, and the
    % pinned fold-run attempt counts.
    properties
        progress_events = {}
        evaluation_count = 0
    end

    methods (Test)

        function adaptiveLinearGrowthAndExactLanding(tc)
            % On a linear path the adaptive step doubles each time, lands exactly on
            % epsilon = 1, and counts every residual call.
            residual_fn = @(z, epsilon) countedLinear(tc, z, epsilon);
            continuation = @coa.shooting.pseudoArclength;
            [points, attempts, info] = continuation(residual_fn, [0; 0], 0, ...
                                                    'metric_mask', [true; false]);
            tc.assertTrue(info.converged, info.reason);
            tc.verifyEqual([points(2:5).step], [0.02, 0.04, 0.08, 0.16], ...
                           'AbsTol', 1e-14);
            tc.verifyEqual(points(end).epsilon, 1);
            tc.verifyEqual(points(end).unknowns, [2; 50], 'AbsTol', 1e-11);
            tc.verifyTrue(all(attempts.corrector_iterations == 0));
            tc.verifyLessThan(numel(points) - 1, 50);
            tc.verifyTrue(all(attempts.residual_evaluations > 0));
            tc.verifyEqual(sum(attempts.residual_evaluations) + 1, tc.evaluation_count);
        end

        function contractionAbortCountsAppliedCorrections(tc)
            % Exceeding max_contraction aborts after the two applied corrections, and
            % the log counts them.
            options = struct('target', -1, 'start_direction', 'increasing', ...
                             'initial_step', 0.2, ...
                             'max_contraction', 1e-12, 'max_steps', 1);
            [~, attempts, info] = ...
                pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options);
            tc.verifyFalse(info.converged);
            tc.verifyFalse(attempts.accepted);
            tc.verifyEqual(attempts.reason, "contraction threshold exceeded");
            tc.verifyEqual(attempts.iterations, 2);
            tc.verifyEqual(attempts.corrector_iterations, 2);
            tc.verifyGreaterThan(attempts.contraction, options.max_contraction);
        end

        function contractionRejectionHalvesUntilAccepted(tc)
            % Contraction rejections halve the step until one is accepted.
            options = struct('target', -1, 'start_direction', 'increasing', ...
                             'initial_step', 0.2, ...
                             'max_contraction', 0.001, 'max_steps', 10);
            [~, attempts, ~] = pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options);
            tc.assertEqual(attempts.reason(1), "contraction threshold exceeded");
            first_accepted = find(attempts.accepted, 1);
            tc.assertNotEmpty(first_accepted);
            tc.verifyEqual(attempts.step(2:first_accepted), ...
                           attempts.step(1:first_accepted - 1) / 2, 'AbsTol', 1e-14);
        end

        function adaptiveFoldRejectsAndRetries(tc)
            % Around a fold the adaptive control rejects, halves, grows and shrinks
            % steps, and reports every attempt.
            options = struct('target', -1, 'start_direction', 'increasing', ...
                             'initial_step', 0.2, ...
                             'progress_fn', @(event) recordProgressEvent(tc, event));
            [points, attempts, info] = ...
                pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options);
            tc.assertTrue(info.converged, info.reason);
            tc.verifyGreaterThan(max([points.unknowns]), 0.5);
            tc.verifyEqual(points(end).epsilon, -1);
            tc.verifyTrue(any(~attempts.accepted));
            first_rejection = find(~attempts.accepted, 1);
            tc.assertLessThan(first_rejection, height(attempts));
            tc.verifyEqual(attempts.step(first_rejection + 1), ...
                           attempts.step(first_rejection) / 2, 'AbsTol', 1e-14);
            tc.verifyTrue(any(attempts.accepted(first_rejection + 1:end)));
            grew = attempts.accepted & attempts.factor > 1 & ~attempts.landing;
            tc.verifyTrue(any(grew));
            shrank = attempts.accepted & attempts.factor < 1 & ~attempts.landing;
            tc.verifyTrue(any(shrank));
            tc.verifyEqual(numel(tc.progress_events), height(attempts));
            tc.verifyEqual(cellfun(@(event) event.accepted, tc.progress_events).', ...
                           attempts.accepted);
        end

        function failedTrialEvaluationsHalveTheStep(tc)
            % A trial point too far off the curve cannot be evaluated: each error
            % a too-large step causes rejects the step, and a smaller one passes.
            identifiers = {'coa:shooting:propagateSegment:InvalidTimeSpan', ...
                           'coa:util:integrateToEnd:IncompletePropagation', ...
                           'emframe:de440:prepareScalar:PreparedOutOfCoverage'};
            options = struct('initial_step', 0.2);
            for identifier = identifiers
                residual_fn = @(z, epsilon) failsOffCurve(identifier{1}, z, epsilon);
                [points, attempts, info] = ...
                    pseudoArclengthWithOptions(residual_fn, 0, 0, options);
                tc.verifyTrue(info.converged, info.reason);
                tc.verifyEqual(points(end).unknowns, 1, 'AbsTol', 1e-10);
                tc.verifyFalse(attempts.accepted(1));
                tc.verifyTrue(startsWith(attempts.reason(1), ...
                                         "trial evaluation failed"));
                tc.verifyEqual(attempts.step(2), attempts.step(1) / 2);
            end
        end

        function otherTrialErrorsPropagate(tc)
            % A programming error must not look like a too-large step.
            residual_fn = @(z, epsilon) failsOffCurve('MATLAB:UndefinedFunction', ...
                                                      z, epsilon);
            options = struct('initial_step', 0.2);
            tc.verifyError(@() pseudoArclengthWithOptions(residual_fn, 0, 0, ...
                                                          options), ...
                           'MATLAB:UndefinedFunction');
        end

        function acceptedStepClearsAnEarlierRejectionReason(tc)
            % Out of steps right after an accepted one, the reason is the steps,
            % not the earlier rejection.
            options = struct('initial_step', 0.2, 'max_steps', 3);
            parabola = @(z, epsilon) deal(z - epsilon^2, sparse(1), -2 * epsilon);
            [~, attempts, info] = pseudoArclengthWithOptions(parabola, 0, 0, options);
            tc.assertFalse(attempts.accepted(1));
            tc.assertTrue(attempts.accepted(end));
            tc.verifyEqual(info.reason, 'maximum steps reached');
        end

        function adaptiveStopsAtMinimumStep(tc)
            % Repeated failures halve the step until it drops below min_step, then stop.
            options = struct('target', -1, 'start_direction', 'increasing', ...
                             'initial_step', 0.2, ...
                             'min_step', 0.1, 'max_corrector_iterations', 1);
            [points, attempts, info] = ...
                pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options);
            tc.verifyFalse(info.converged);
            tc.verifyTrue(contains(info.reason, 'minimum step'));
            tc.verifyEqual(numel(points), 1);
            tc.verifyEqual(attempts.step, [0.2; 0.1], 'AbsTol', 1e-14);
            tc.verifyFalse(any(attempts.accepted));
        end

        function stepFactorFormulaAndUnavailableRatios(tc)
            % adaptiveStepFactor follows omega^((k_target - k) / (2(k - 1))), its limits
            % and the angle guard, clamped to [0.5, 2].
            step_settings = struct('target_iterations', 3, 'nominal_angle', 0.1);
            factor = @coa.shooting.internal.adaptiveStepFactor;
            tc.verifyEqual(factor(4, 0.25, 0, step_settings), 0.25^(-1 / 6), ...
                           'AbsTol', 1e-14);
            tc.verifyEqual(factor(0, NaN, 0, step_settings), 0.5);
            tc.verifyEqual(factor(2, 0, 0, step_settings), 0.5);
            tc.verifyEqual(factor(3, 0, 0, step_settings), 1);
            tc.verifyEqual(factor(4, 0, 0, step_settings), 2);
            [value, diagnostic] = factor(4, NaN, 0.15, step_settings);
            tc.verifyEqual(value, 1.5, 'AbsTol', 1e-14);
            tc.verifyNotEmpty(diagnostic);
            tc.verifyEqual(factor(2, 0.1, 1, step_settings), 2);
            tc.verifyEqual(factor(2, Inf, 0, step_settings), 2);
        end

        function convergedStepIsKeptUnlessTheTangentTurns(tc)
            % A slow but converged step only shrinks the next step (Allgower &
            % Georg 6.2.1); only the angle guard or a bad ratio rejects it.
            step_settings = struct('target_iterations', 3, 'nominal_angle', 0.1);
            factor = @coa.shooting.internal.adaptiveStepFactor;
            [value, ~, reject] = factor(4, 1e-8, 0, step_settings);
            tc.verifyEqual(value, 2);
            tc.verifyFalse(reject);
            [~, ~, reject] = factor(2, 0.1, 0.2, step_settings);
            tc.verifyTrue(reject);
            [~, ~, reject] = factor(2, Inf, 0, step_settings);
            tc.verifyTrue(reject);
        end

        function multiplierOnlyCorrectionsReportUnavailableRatios(tc)
            % Corrections that move only unmetered unknowns leave both ratios
            % unavailable and the factor at 1.
            options = struct('metric_mask', [true; false], 'initial_step', 0.1, ...
                             'max_corrector_iterations', 30, 'max_steps', 1);
            [~, attempts, ~] = ...
                pseudoArclengthWithOptions(@multiplierOnlyToy, [0; 0], 0, options);
            tc.assertTrue(attempts.accepted, char(attempts.reason));
            tc.verifyGreaterThan(attempts.corrector_iterations, 1);
            tc.verifyTrue(isnan(attempts.contraction));
            tc.verifyTrue(isnan(attempts.omega));
            tc.verifyTrue(contains(attempts.diagnostic, ...
                                   "contraction ratio unavailable"));
            tc.verifyTrue(contains(attempts.diagnostic, "progress ratio unavailable"));
            tc.verifyEqual(attempts.factor, 1);
        end

        function foldRunAttemptCountsArePinned(tc)
            % The fold run's attempt, iteration and evaluation counts in both step
            % controls, pinned so a refactor that changes the path shows up.
            options = struct('target', -1, 'start_direction', 'increasing', ...
                             'step_control', 'fixed');
            [points, attempts, info] = ...
                pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options);
            tc.verifyEqual(info.reason, 'target reached');
            counts = [numel(points), height(attempts), sum(attempts.accepted)];
            tc.verifyEqual(counts, [169, 168, 168]);
            tc.verifyEqual(sum(attempts.iterations), 336);
            tc.verifyEqual(sum(attempts.residual_evaluations), 507);
            tc.verifyEqual(sum([points.step]), 3.3441011484096945, 'AbsTol', 1e-12);

            options.step_control = 'adaptive';
            [points, attempts, info] = ...
                pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options);
            tc.verifyEqual(info.reason, 'target reached');
            counts = [numel(points), height(attempts), sum(attempts.accepted)];
            tc.verifyEqual(counts, [43, 43, 42]);
            tc.verifyEqual(sum(attempts.iterations), 108);
            tc.verifyEqual(sum(attempts.residual_evaluations), 155);
            tc.verifyEqual(unique(attempts.reason(~attempts.accepted)), ...
                           "adaptive step factor reached rejection limit");
            tc.verifyEqual(sum([points.step]), 3.3429537420760047, 'AbsTol', 1e-12);
        end

    end
end

function varargout = countedLinear(tc, z, epsilon)
    % toys.linearToy that counts its calls on the test case.
    tc.evaluation_count = tc.evaluation_count + 1;
    [varargout{1:nargout}] = toys.linearToy(z, epsilon);
end

function [residual, jacobian, partial] = multiplierOnlyToy(z, epsilon)
    % z(1) = 0 is fixed and only the unmetered z(2) moves; the 1.5 Jacobian entry slows
    % its correction on purpose.
    residual = [z(1); z(2) - epsilon^2];
    jacobian = sparse(diag([1, 1.5]));
    partial = [0; -2 * epsilon];
end

function [residual, jacobian, partial] = failsOffCurve(identifier, z, epsilon)
    % The curve z = epsilon^2, with an error where the point is over 0.01 off it.
    residual = z - epsilon^2;
    if abs(residual) > 0.01
        error(identifier, 'Simulated failure.');
    end
    jacobian = sparse(1);
    partial = -2 * epsilon;
end
