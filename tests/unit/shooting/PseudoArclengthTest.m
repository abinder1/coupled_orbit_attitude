% Copyright (c) 2026 Andrew Binder

classdef PseudoArclengthTest < matlab.unittest.TestCase
    % Tests eq:hh-tangent, eq:hh-arclength and eq:hh-step-control on scalar
    % and two-unknown toy residuals with known solution paths.
    properties
        progress_events = {}
        evaluation_count = 0
    end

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
            [~, log, info] = continueWith(@foldToy, 0, 0, options);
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
            [~, log, ~] = continueWith(@foldToy, 0, 0, options);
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
                             'progress_fn', @(event) recordEvent(tc, event));
            [path, log, info] = continueWith(@foldToy, 0, 0, options);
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
            [path, log, info] = continueWith(@foldToy, 0, 0, options);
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
                continueWith(@multiplierOnlyToy, [0; 0], 0, options);
            tc.assertTrue(log.accepted, char(log.reason));
            tc.verifyGreaterThan(log.corrector_iterations, 1);
            tc.verifyTrue(isnan(log.contraction));
            tc.verifyTrue(isnan(log.omega));
            tc.verifyTrue(contains(log.diagnostic, "contraction ratio unavailable"));
            tc.verifyTrue(contains(log.diagnostic, "progress ratio unavailable"));
            tc.verifyEqual(log.factor, 1);
        end

        function traversesFoldAndLandsOnDescendingBranch(tc)
            % Fixed steps follow epsilon = 4z(1 - z) through the fold with unit tangents
            % and exact arclength steps.
            options = struct('target', -1, 'step_control', 'fixed');
            [path, log, info] = continueWith(@foldToy, 0, 0, options);
            tc.verifyTrue(info.converged, info.reason);
            states = [path.unknowns];
            epsilons = [path.epsilon];
            tangents = [path.tangent];
            tc.verifyGreaterThan(max(states), 0.5);
            tc.verifyTrue(any(tangents(2, :) > 0) && any(tangents(2, :) < 0));
            tc.verifyEqual(epsilons(end), -1);
            tc.verifyEqual(states(end), (1 + sqrt(2)) / 2, 'AbsTol', 1e-10);
            tc.verifyLessThan(max(abs(epsilons - 4 * states .* (1 - states))), 1e-11);
            tc.verifyEqual(sum(tangents.^2, 1), ones(size(epsilons)), 'AbsTol', 1e-12);
            tc.verifyLessThan(max(abs((-4 + 8 * states) .* tangents(1, :) + ...
                                      tangents(2, :))), 1e-11);
            tc.verifyEqual([path(2:end - 1).step], ...
                           0.02 * ones(1, numel(path) - 2), 'AbsTol', 1e-14);
            for k = 2:numel(path) - 1
                difference = [states(k) - states(k - 1); ...
                              epsilons(k) - epsilons(k - 1)];
                tc.verifyEqual(tangents(:, k - 1).' * difference, path(k).step, ...
                               'AbsTol', 1e-11);
            end
            tc.verifyTrue(all(log.accepted));
            tc.verifyTrue(log.landing(end));
            tc.verifyEqual(height(log), numel(path) - 1);
        end

        function metricExcludesMultipliersAndLinearToyLandsExactly(tc)
            % The masked metric normalizes the tangent over z(1) and epsilon only, and
            % the linear toy lands exactly.
            options = struct('metric_mask', [true; false], 'step_control', 'fixed');
            [path, log, info] = ...
                continueWith(@linearToy, [0; 0], 0, options);
            tc.verifyTrue(info.converged, info.reason);
            tc.verifyEqual(path(1).tangent, [2; 50; 1] / sqrt(5), 'AbsTol', 1e-12);
            tc.verifyEqual(path(end).epsilon, 1);
            tc.verifyEqual(path(end).unknowns, [2; 50], 'AbsTol', 1e-11);
            tc.verifyTrue(log.landing(end));
            tc.verifyLessThanOrEqual(path(end).step, 0.02);
        end

        function landingDetectsCorrectedCrossing(tc)
            % A target the predictor misses but the corrector crosses triggers the
            % crossing refinement.
            options = struct('target', -1, 'step_control', 'fixed');
            [reference, ~, info] = ...
                continueWith(@foldToy, 0, 0, options);
            tc.assertTrue(info.converged);
            index = find([reference.epsilon] < -0.1, 1);
            previous = reference(index - 1);
            predicted = previous.epsilon + 0.02 * previous.tangent(end);
            options.target = (predicted + reference(index).epsilon) / 2;
            options.max_steps = 400;
            [path, log, info] = continueWith(@foldToy, 0, 0, options);
            tc.verifyTrue(info.converged, info.reason);
            if info.converged
                tc.verifyEqual(path(end).epsilon, options.target);
                tc.verifyTrue(any(log.reason == "target crossing refinement"));
                tc.verifyEqual(log.attempt, (1:height(log)).');
            end
        end

        function foldRunAttemptCountsArePinned(tc)
            % The fold run's attempt, iteration and evaluation counts in both step
            % controls, pinned before pseudoArclength is split.
            options = struct('target', -1, 'step_control', 'fixed');
            [path, log, info] = continueWith(@foldToy, 0, 0, options);
            tc.verifyEqual(info.reason, 'target reached');
            tc.verifyEqual([numel(path), height(log), sum(log.accepted)], [169, 168, 168]);
            tc.verifyEqual(sum(log.iterations), 336);
            tc.verifyEqual(sum(log.residual_evaluations), 507);
            tc.verifyEqual(sum([path.step]), 3.3441011484096945, 'AbsTol', 1e-12);

            options.step_control = 'adaptive';
            [path, log, info] = continueWith(@foldToy, 0, 0, options);
            tc.verifyEqual(info.reason, 'target reached');
            tc.verifyEqual([numel(path), height(log), sum(log.accepted)], [43, 43, 42]);
            tc.verifyEqual(sum(log.iterations), 108);
            tc.verifyEqual(sum(log.residual_evaluations), 155);
            tc.verifyEqual(unique(log.reason(~log.accepted)), ...
                           "adaptive step factor reached rejection limit");
            tc.verifyEqual(sum([path.step]), 3.3429537420760047, 'AbsTol', 1e-12);
        end

        function failedLandingPolishIsLoggedAndStops(tc)
            % A landing whose fixed-epsilon Newton polish fails is logged with a
            % "landing: " reason and stops fixed-step continuation.
            options = struct('target', 0.5, 'step_control', 'fixed');
            [path, log, info] = continueWith(@singularAtHalfToy, 0, 0, options);
            reason = 'landing: singular or ill-conditioned Newton Jacobian';
            tc.verifyFalse(info.converged);
            tc.verifyEqual(info.reason, reason);
            tc.verifyEqual(numel(path), 27);
            tc.verifyTrue(log.landing(end));
            tc.verifyFalse(log.accepted(end));
            tc.verifyEqual(log.reason(end), string(reason));
        end

        function failedCorrectorIsLoggedAndStops(tc)
            % In fixed mode a corrector failure is logged and stops the continuation.
            options = struct('target', -1, 'initial_step', 0.3, ...
                             'max_corrector_iterations', 1, 'step_control', 'fixed');
            [path, log, info] = continueWith(@foldToy, 0, 0, options);
            tc.verifyFalse(info.converged);
            tc.verifyEqual(info.reason, 'maximum corrector iterations reached');
            tc.verifyEqual(numel(path), 1);
            tc.verifyEqual(height(log), 1);
            tc.verifyFalse(log.accepted(1));
            tc.verifyEqual(log.reason(1), string(info.reason));
        end

        function maximumStepsStopsWithoutClaimingSuccess(tc)
            % Running out of steps reports converged = false.
            options = struct('max_steps', 2, 'step_control', 'fixed');
            [path, log, info] = ...
                continueWith(@linearToy, [0; 0], 0, options);
            tc.verifyFalse(info.converged);
            tc.verifyEqual(info.reason, 'maximum steps reached');
            tc.verifyEqual(numel(path), 3);
            tc.verifyEqual(height(log), 2);
        end

        function rejectsBadInitialPoint(tc)
            % A starting point that is not a root raises an error.
            tc.verifyError(@() coa.shooting.pseudoArclength(@foldToy, 0.1, 0), ...
                           'coa:shooting:pseudoArclength:BadInitialPoint');
        end

        function failureWithoutInfoRaisesWarning(tc)
            % A failed run without the info output warns instead of failing silently.
            options = struct('max_steps', 1, 'step_control', 'fixed');
            tc.verifyWarning(@() continueWith(@linearToy, [0; 0], 0, options), ...
                             'coa:shooting:pseudoArclength:NotConverged');
        end

        function rejectsSingularInitialTangent(tc)
            % Starting at the fold, where the Jacobian is singular, raises an error.
            tc.verifyError(@() coa.shooting.pseudoArclength(@foldToy, 0.5, 1), ...
                           'coa:shooting:pseudoArclength:BadInitialTangent');
        end

        function progressCallbackReceivesAcceptedAndFailedAttempts(tc)
            % progress_fn sees every attempt, accepted or failed, with the corrected
            % epsilon.
            options = struct('metric_mask', [true; false], 'initial_step', 0.3, ...
                             'progress_fn', @(event) recordEvent(tc, event), ...
                             'step_control', 'fixed');
            [path, log, info] = ...
                continueWith(@linearToy, [0; 0], 0, options);
            tc.assertTrue(info.converged);
            tc.verifyEqual(numel(tc.progress_events), height(log));
            tc.verifyTrue(all(cellfun(@(event) event.accepted, tc.progress_events)));
            tc.verifyEqual(tc.progress_events{end}.epsilon, 1);
            tc.verifyTrue(tc.progress_events{end}.landing);
            for k = 1:numel(tc.progress_events)
                tc.verifyEqual(tc.progress_events{k}.unknowns, path(k + 1).unknowns);
            end

            tc.progress_events = {};
            options = struct('target', -1, 'initial_step', 0.3, ...
                             'max_corrector_iterations', 1, ...
                             'progress_fn', @(event) recordEvent(tc, event), ...
                             'step_control', 'fixed');
            [~, ~, info] = continueWith(@foldToy, 0, 0, options);
            tc.verifyFalse(info.converged);
            tc.verifyEqual(numel(tc.progress_events), 1);
            tc.verifyFalse(tc.progress_events{1}.accepted);
            tc.verifyEmpty(tc.progress_events{1}.unknowns);
            tc.verifyEqual(tc.progress_events{1}.reason, string(info.reason));
        end

    end
end

function varargout = continueWith(residual_fn, unknowns, epsilon, options)
    % Call pseudoArclength with a struct of its name-value options.
    arguments_cell = namedargs2cell(options);
    [varargout{1:nargout}] = coa.shooting.pseudoArclength(residual_fn, unknowns, ...
                                                          epsilon, arguments_cell{:});
end

function recordEvent(tc, event)
    % progress_fn that stores each event on the test case.
    tc.progress_events{end + 1} = event;
end

function varargout = countedLinear(tc, z, epsilon)
    % linearToy that counts its calls on the test case.
    tc.evaluation_count = tc.evaluation_count + 1;
    [varargout{1:nargout}] = linearToy(z, epsilon);
end

function [residual, jacobian, partial] = foldToy(z, epsilon)
    % epsilon = 4z(1 - z): a fold at z = 1/2, epsilon = 1.
    residual = epsilon - 4 * z * (1 - z);
    jacobian = sparse(-4 + 8 * z);
    partial = 1;
end

function [residual, jacobian, partial] = singularAtHalfToy(z, epsilon)
    % foldToy, but with a zero Jacobian at exactly epsilon = 0.5, which only the
    % landing polish evaluates.
    [residual, jacobian, partial] = foldToy(z, epsilon);
    if epsilon == 0.5
        jacobian = sparse(0);
    end
end

function [residual, jacobian, partial] = linearToy(z, epsilon)
    % z = [2; 50] epsilon, a straight path.
    residual = z - [2; 50] * epsilon;
    jacobian = speye(2);
    partial = [-2; -50];
end

function [residual, jacobian, partial] = multiplierOnlyToy(z, epsilon)
    % z(1) = 0 is fixed and only the unmetered z(2) moves; the 1.5 Jacobian entry slows
    % its correction on purpose.
    residual = [z(1); z(2) - epsilon^2];
    jacobian = sparse(diag([1, 1.5]));
    partial = [0; -2 * epsilon];
end
