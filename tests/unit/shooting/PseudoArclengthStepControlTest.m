% Copyright (c) 2026 Andrew Binder

classdef PseudoArclengthStepControlTest < matlab.unittest.TestCase
    % Tests eq:hh-step-control: adaptive step growth, contraction and angle
    % rejection, the minimum step, and the pinned fold-run attempt counts.
    properties
        progress_events = {}
        evaluation_count = 0
    end

    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test and the shared test helpers on the path.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'), fullfile(root, 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function adaptiveLinearGrowthAndExactLanding(tc)
            % On a linear path the adaptive step doubles each time, lands exactly on
            % epsilon = 1, and counts every residual call.
            residual_fn = @(z, epsilon) countedLinear(tc, z, epsilon);
            continuation = @coa.shooting.pseudoArclength;
            [path, log, info] = continuation(residual_fn, [0; 0], 0, ...
                                             'metric_mask', [true; false]);
            tc.assertTrue(info.converged, info.reason);
            tc.verifyEqual([path(2:5).step], [0.02, 0.04, 0.08, 0.16], ...
                           'AbsTol', 1e-14);
            tc.verifyEqual(path(end).epsilon, 1);
            tc.verifyEqual(path(end).unknowns, [2; 50], 'AbsTol', 1e-11);
            tc.verifyTrue(all(log.corrector_iterations == 0));
            tc.verifyLessThan(numel(path) - 1, 50);
            tc.verifyTrue(all(log.residual_evaluations > 0));
            tc.verifyEqual(sum(log.residual_evaluations) + 1, tc.evaluation_count);
        end

        function contractionAbortCountsAppliedCorrections(tc)
            % Exceeding max_contraction aborts after the two applied corrections, and
            % the log counts them.
            options = struct('target', -1, 'initial_step', 0.2, ...
                             'max_contraction', 1e-12, 'max_steps', 1);
            [~, log, info] = pseudoArclengthWithOptions(@foldToy, 0, 0, options);
            tc.verifyFalse(info.converged);
            tc.verifyFalse(log.accepted);
            tc.verifyEqual(log.reason, "contraction threshold exceeded");
            tc.verifyEqual(log.iterations, 2);
            tc.verifyEqual(log.corrector_iterations, 2);
            tc.verifyGreaterThan(log.contraction, options.max_contraction);
        end

        function contractionRejectionHalvesUntilAccepted(tc)
            % Contraction rejections halve the step until one is accepted.
            options = struct('target', -1, 'initial_step', 0.2, ...
                             'max_contraction', 0.001, 'max_steps', 10);
            [~, log, ~] = pseudoArclengthWithOptions(@foldToy, 0, 0, options);
            tc.assertEqual(log.reason(1), "contraction threshold exceeded");
            first_accepted = find(log.accepted, 1);
            tc.assertNotEmpty(first_accepted);
            tc.verifyEqual(log.step(2:first_accepted), ...
                           log.step(1:first_accepted - 1) / 2, 'AbsTol', 1e-14);
        end

        function adaptiveFoldRejectsAndRetries(tc)
            % Around a fold the adaptive control rejects, halves, grows and shrinks
            % steps, and reports every attempt.
            options = struct('target', -1, 'initial_step', 0.2, ...
                             'progress_fn', @(event) recordProgressEvent(tc, event));
            [path, log, info] = pseudoArclengthWithOptions(@foldToy, 0, 0, options);
            tc.assertTrue(info.converged, info.reason);
            tc.verifyGreaterThan(max([path.unknowns]), 0.5);
            tc.verifyEqual(path(end).epsilon, -1);
            tc.verifyTrue(any(~log.accepted));
            first_rejection = find(~log.accepted, 1);
            tc.assertLessThan(first_rejection, height(log));
            tc.verifyEqual(log.step(first_rejection + 1), ...
                           log.step(first_rejection) / 2, 'AbsTol', 1e-14);
            tc.verifyTrue(any(log.accepted(first_rejection + 1:end)));
            tc.verifyTrue(any(log.accepted & log.factor > 1 & ~log.landing));
            tc.verifyTrue(any(log.accepted & log.factor < 1 & ~log.landing));
            tc.verifyEqual(numel(tc.progress_events), height(log));
            tc.verifyEqual(cellfun(@(event) event.accepted, tc.progress_events).', ...
                           log.accepted);
        end

        function adaptiveStopsAtMinimumStep(tc)
            % Repeated failures halve the step until it drops below min_step, then stop.
            options = struct('target', -1, 'initial_step', 0.2, ...
                             'min_step', 0.1, 'max_corrector_iterations', 1);
            [path, log, info] = pseudoArclengthWithOptions(@foldToy, 0, 0, options);
            tc.verifyFalse(info.converged);
            tc.verifyTrue(contains(info.reason, 'minimum step'));
            tc.verifyEqual(numel(path), 1);
            tc.verifyEqual(log.step, [0.2; 0.1], 'AbsTol', 1e-14);
            tc.verifyFalse(any(log.accepted));
        end

        function stepFactorFormulaAndUnavailableRatios(tc)
            % adaptiveStepFactor follows omega^((k_target - k) / (2(k - 1))), its limits
            % and the angle guard, clamped to [0.5, 2].
            settings = struct('target_iterations', 3, 'nominal_angle', 0.1);
            factor = @coa.shooting.internal.adaptiveStepFactor;
            tc.verifyEqual(factor(4, 0.25, 0, settings), 0.25^(-1 / 6), ...
                           'AbsTol', 1e-14);
            tc.verifyEqual(factor(0, NaN, 0, settings), 0.5);
            tc.verifyEqual(factor(2, 0, 0, settings), 0.5);
            tc.verifyEqual(factor(3, 0, 0, settings), 1);
            tc.verifyEqual(factor(4, 0, 0, settings), 2);
            [value, diagnostic] = factor(4, NaN, 0.15, settings);
            tc.verifyEqual(value, 1.5, 'AbsTol', 1e-14);
            tc.verifyNotEmpty(diagnostic);
            tc.verifyEqual(factor(2, 0.1, 1, settings), 2);
            tc.verifyEqual(factor(2, Inf, 0, settings), 2);
        end

        function convergedStepIsKeptUnlessTheTangentTurns(tc)
            % A slow but converged step only shrinks the next step (Allgower &
            % Georg 6.2.1); only the angle guard or a bad ratio rejects it.
            settings = struct('target_iterations', 3, 'nominal_angle', 0.1);
            factor = @coa.shooting.internal.adaptiveStepFactor;
            [value, ~, reject] = factor(4, 1e-8, 0, settings);
            tc.verifyEqual(value, 2);
            tc.verifyFalse(reject);
            [~, ~, reject] = factor(2, 0.1, 0.2, settings);
            tc.verifyTrue(reject);
            [~, ~, reject] = factor(2, Inf, 0, settings);
            tc.verifyTrue(reject);
        end

        function multiplierOnlyCorrectionsReportUnavailableRatios(tc)
            % Corrections that move only unmetered unknowns leave both ratios
            % unavailable and the factor at 1.
            options = struct('metric_mask', [true; false], 'initial_step', 0.1, ...
                             'max_corrector_iterations', 30, 'max_steps', 1);
            [~, log, ~] = ...
                pseudoArclengthWithOptions(@multiplierOnlyToy, [0; 0], 0, options);
            tc.assertTrue(log.accepted, char(log.reason));
            tc.verifyGreaterThan(log.corrector_iterations, 1);
            tc.verifyTrue(isnan(log.contraction));
            tc.verifyTrue(isnan(log.omega));
            tc.verifyTrue(contains(log.diagnostic, "contraction ratio unavailable"));
            tc.verifyTrue(contains(log.diagnostic, "progress ratio unavailable"));
            tc.verifyEqual(log.factor, 1);
        end

        function foldRunAttemptCountsArePinned(tc)
            % The fold run's attempt, iteration and evaluation counts in both step
            % controls, pinned before pseudoArclength is split.
            options = struct('target', -1, 'step_control', 'fixed');
            [path, log, info] = pseudoArclengthWithOptions(@foldToy, 0, 0, options);
            tc.verifyEqual(info.reason, 'target reached');
            tc.verifyEqual([numel(path), height(log), sum(log.accepted)], ...
                           [169, 168, 168]);
            tc.verifyEqual(sum(log.iterations), 336);
            tc.verifyEqual(sum(log.residual_evaluations), 507);
            tc.verifyEqual(sum([path.step]), 3.3441011484096945, 'AbsTol', 1e-12);

            options.step_control = 'adaptive';
            [path, log, info] = pseudoArclengthWithOptions(@foldToy, 0, 0, options);
            tc.verifyEqual(info.reason, 'target reached');
            tc.verifyEqual([numel(path), height(log), sum(log.accepted)], [43, 43, 42]);
            tc.verifyEqual(sum(log.iterations), 108);
            tc.verifyEqual(sum(log.residual_evaluations), 155);
            tc.verifyEqual(unique(log.reason(~log.accepted)), ...
                           "adaptive step factor reached rejection limit");
            tc.verifyEqual(sum([path.step]), 3.3429537420760047, 'AbsTol', 1e-12);
        end

    end
end

function varargout = countedLinear(tc, z, epsilon)
    % linearToy that counts its calls on the test case.
    tc.evaluation_count = tc.evaluation_count + 1;
    [varargout{1:nargout}] = linearToy(z, epsilon);
end

function [residual, jacobian, partial] = multiplierOnlyToy(z, epsilon)
    % z(1) = 0 is fixed and only the unmetered z(2) moves; the 1.5 Jacobian entry slows
    % its correction on purpose.
    residual = [z(1); z(2) - epsilon^2];
    jacobian = sparse(diag([1, 1.5]));
    partial = [0; -2 * epsilon];
end
