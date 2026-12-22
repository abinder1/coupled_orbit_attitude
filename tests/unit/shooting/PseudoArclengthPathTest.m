% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PseudoArclengthPathTest < matlab.unittest.TestCase
    % Tests for coa.shooting.pseudoArclength (eq:hh-tangent, eq:hh-arclength):
    % paths through a fold and along a line, target landing, failure
    % reporting, input errors and progress events.
    properties
        progress_events = {}
    end

    methods (Test)

        function traversesFoldAndLandsOnDescendingBranch(tc)
            % Fixed steps follow epsilon = 4z(1 - z) through the fold with unit tangents
            % and exact arclength steps.
            options = struct('target', -1, 'start_direction', 'increasing', ...
                             'step_control', 'fixed');
            [points, attempts, info] = ...
                pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options);
            tc.verifyTrue(info.converged, info.reason);
            states = [points.unknowns];
            epsilons = [points.epsilon];
            tangents = [points.tangent];
            tc.verifyGreaterThan(max(states), 0.5);
            tc.verifyTrue(any(tangents(2, :) > 0) && any(tangents(2, :) < 0));
            tc.verifyEqual(epsilons(end), -1);
            tc.verifyEqual(states(end), (1 + sqrt(2)) / 2, 'AbsTol', 1e-10);
            tc.verifyLessThan(max(abs(epsilons - 4 * states .* (1 - states))), 1e-11);
            tc.verifyEqual(sum(tangents.^2, 1), ones(size(epsilons)), 'AbsTol', 1e-12);
            tc.verifyLessThan(max(abs((-4 + 8 * states) .* tangents(1, :) + ...
                                      tangents(2, :))), 1e-11);
            tc.verifyEqual([points(2:end - 1).step], ...
                           0.02 * ones(1, numel(points) - 2), 'AbsTol', 1e-14);
            for k = 2:numel(points) - 1
                difference = [states(k) - states(k - 1); ...
                              epsilons(k) - epsilons(k - 1)];
                tc.verifyEqual(tangents(:, k - 1).' * difference, points(k).step, ...
                               'AbsTol', 1e-11);
            end
            tc.verifyTrue(all(attempts.accepted));
            tc.verifyTrue(attempts.landing(end));
            tc.verifyEqual(height(attempts), numel(points) - 1);
        end

        function metricExcludesMultipliersAndLinearToyLandsExactly(tc)
            % The masked metric normalizes the tangent over z(1) and epsilon only, and
            % the linear toy lands exactly.
            options = struct('metric_mask', [true; false], 'step_control', 'fixed');
            [points, attempts, info] = ...
                pseudoArclengthWithOptions(@toys.linearToy, [0; 0], 0, options);
            tc.verifyTrue(info.converged, info.reason);
            tc.verifyEqual(points(1).tangent, [2; 50; 1] / sqrt(5), 'AbsTol', 1e-12);
            tc.verifyEqual(points(end).epsilon, 1);
            tc.verifyEqual(points(end).unknowns, [2; 50], 'AbsTol', 1e-11);
            tc.verifyTrue(attempts.landing(end));
            tc.verifyLessThanOrEqual(points(end).step, 0.02);
        end

        function landingDetectsCorrectedCrossing(tc)
            % A target the predictor misses but the corrector crosses triggers the
            % crossing refinement.
            options = struct('target', -1, 'start_direction', 'increasing', ...
                             'step_control', 'fixed');
            [reference, ~, info] = ...
                pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options);
            tc.assertTrue(info.converged);
            first_past = find([reference.epsilon] < -0.1, 1);
            previous = reference(first_past - 1);
            predicted = previous.epsilon + 0.02 * previous.tangent(end);
            options.target = (predicted + reference(first_past).epsilon) / 2;
            options.max_steps = 400;
            [points, attempts, info] = ...
                pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options);
            tc.verifyTrue(info.converged, info.reason);
            if info.converged
                tc.verifyEqual(points(end).epsilon, options.target);
                tc.verifyTrue(any(attempts.reason == "target crossing refinement"));
                tc.verifyEqual(attempts.attempt, (1:height(attempts)).');
            end
        end

        function startsTowardATargetBelowTheStart(tc)
            % From epsilon = 1 the walk goes down to a target of 0 in both step
            % controls; 'increasing' walks away until the steps run out.
            for control = {'fixed', 'adaptive'}
                options = struct('target', 0, 'step_control', control{1}, ...
                                 'metric_mask', [true; false]);
                [points, ~, info] = ...
                    pseudoArclengthWithOptions(@toys.linearToy, [2; 50], 1, options);
                tc.verifyTrue(info.converged, info.reason);
                tc.verifyEqual(points(end).epsilon, 0);
                tc.verifyLessThan(max(diff([points.epsilon])), 0);
            end
            options = struct('target', 0, 'start_direction', 'increasing', ...
                             'max_steps', 20);
            [points, ~, info] = ...
                pseudoArclengthWithOptions(@toys.linearToy, [2; 50], 1, options);
            tc.verifyFalse(info.converged);
            tc.verifyGreaterThan(points(end).epsilon, 1);
        end

        function landingToleranceTightensOnlyTheLanding(tc)
            % Loose corrections leave accepted points off the curve; the landing
            % one, corrected to landing_tolerance, is on it. A landing tolerance
            % looser than the residual tolerance changes nothing.
            options = struct('residual_tolerance', 1e-3, 'step_tolerance', 1e-2, ...
                             'initial_step', 0.05, 'target', 0.5);
            on_curve = @(point) abs(toys.foldToy(point.unknowns, point.epsilon));
            loose = pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options);
            tc.assertGreaterThan(on_curve(loose(end)), 1e-10);

            options.landing_tolerance = 1e-12;
            points = pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options);
            tc.verifyLessThan(on_curve(points(end)), options.landing_tolerance);
            tc.verifyEqual(points(1:end - 1), loose(1:end - 1));

            options.landing_tolerance = 1;
            tc.verifyEqual(pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options), ...
                           loose);
        end

        function failedLandingEvaluationIsLoggedAndStops(tc)
            % An evaluation that fails at the landing epsilon rejects the landing
            % and keeps the accepted points.
            identifier = 'coa:util:integrateToEnd:IncompletePropagation';
            options = struct('target', 0.5, 'step_control', 'fixed');
            residual_fn = @(z, epsilon) failsAtHalfToy(identifier, z, epsilon);
            [points, attempts, info] = ...
                pseudoArclengthWithOptions(residual_fn, 0, 0, options);
            tc.verifyFalse(info.converged);
            tc.verifySubstring(info.reason, 'trial evaluation failed');
            tc.verifyEqual(numel(points), 27);
            tc.verifyTrue(attempts.landing(end));
            tc.verifyFalse(attempts.accepted(end));
        end

        function failedLandingPolishIsLoggedAndStops(tc)
            % A landing whose fixed-epsilon Newton polish fails is logged with a
            % "landing: " reason and stops fixed-step continuation.
            options = struct('target', 0.5, 'step_control', 'fixed');
            [points, attempts, info] = ...
                pseudoArclengthWithOptions(@singularAtHalfToy, 0, 0, options);
            reason = 'landing: singular or ill-conditioned Newton Jacobian';
            tc.verifyFalse(info.converged);
            tc.verifyEqual(info.reason, reason);
            tc.verifyEqual(numel(points), 27);
            tc.verifyTrue(attempts.landing(end));
            tc.verifyFalse(attempts.accepted(end));
            tc.verifyEqual(attempts.reason(end), string(reason));
        end

        function failedCorrectorIsLoggedAndStops(tc)
            % In fixed mode a corrector failure is logged and stops the continuation.
            options = struct('target', -1, 'start_direction', 'increasing', ...
                             'initial_step', 0.3, ...
                             'max_corrector_iterations', 1, 'step_control', 'fixed');
            [points, attempts, info] = ...
                pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options);
            tc.verifyFalse(info.converged);
            tc.verifyEqual(info.reason, 'maximum corrector iterations reached');
            tc.verifyEqual(numel(points), 1);
            tc.verifyEqual(height(attempts), 1);
            tc.verifyFalse(attempts.accepted(1));
            tc.verifyEqual(attempts.reason(1), string(info.reason));
        end

        function maximumStepsStopsWithoutClaimingSuccess(tc)
            % Running out of steps reports converged = false.
            options = struct('max_steps', 2, 'step_control', 'fixed');
            [points, attempts, info] = ...
                pseudoArclengthWithOptions(@toys.linearToy, [0; 0], 0, options);
            tc.verifyFalse(info.converged);
            tc.verifyEqual(info.reason, 'maximum steps reached');
            tc.verifyEqual(numel(points), 3);
            tc.verifyEqual(height(attempts), 2);
        end

        function rejectsBadInitialPoint(tc)
            % A starting point that is not a root raises an error.
            tc.verifyError(@() coa.shooting.pseudoArclength(@toys.foldToy, 0.1, 0), ...
                           'coa:shooting:pseudoArclength:BadInitialPoint');
        end

        function failureWithoutInfoRaisesWarning(tc)
            % A failed run without the info output warns instead of failing silently.
            options = struct('max_steps', 1, 'step_control', 'fixed');
            run_one_step = @() pseudoArclengthWithOptions(@toys.linearToy, [0; 0], ...
                                                          0, options);
            tc.verifyWarning(run_one_step, 'coa:shooting:pseudoArclength:NotConverged');
        end

        function rejectsSingularInitialTangent(tc)
            % Starting at the fold, where the Jacobian is singular, raises an error.
            tc.verifyError(@() coa.shooting.pseudoArclength(@toys.foldToy, 0.5, 1), ...
                           'coa:shooting:pseudoArclength:BadInitialTangent');
        end

        function progressCallbackReceivesAcceptedAndFailedAttempts(tc)
            % progress_fn sees every attempt, accepted or failed, with the corrected
            % epsilon.
            options = struct('metric_mask', [true; false], 'initial_step', 0.3, ...
                             'progress_fn', @(event) recordProgressEvent(tc, event), ...
                             'step_control', 'fixed');
            [points, attempts, info] = ...
                pseudoArclengthWithOptions(@toys.linearToy, [0; 0], 0, options);
            tc.assertTrue(info.converged);
            tc.verifyEqual(numel(tc.progress_events), height(attempts));
            tc.verifyTrue(all(cellfun(@(event) event.accepted, tc.progress_events)));
            tc.verifyEqual(tc.progress_events{end}.epsilon, 1);
            tc.verifyTrue(tc.progress_events{end}.landing);
            for k = 1:numel(tc.progress_events)
                tc.verifyEqual(tc.progress_events{k}.unknowns, points(k + 1).unknowns);
            end

            tc.progress_events = {};
            options = struct('target', -1, 'start_direction', 'increasing', ...
                             'initial_step', 0.3, ...
                             'max_corrector_iterations', 1, ...
                             'progress_fn', @(event) recordProgressEvent(tc, event), ...
                             'step_control', 'fixed');
            [~, ~, info] = pseudoArclengthWithOptions(@toys.foldToy, 0, 0, options);
            tc.verifyFalse(info.converged);
            tc.verifyEqual(numel(tc.progress_events), 1);
            tc.verifyFalse(tc.progress_events{1}.accepted);
            tc.verifyEmpty(tc.progress_events{1}.unknowns);
            tc.verifyEqual(tc.progress_events{1}.reason, string(info.reason));
        end

    end
end

function [residual, jacobian, partial] = singularAtHalfToy(z, epsilon)
    % toys.foldToy, but with a zero Jacobian at exactly epsilon = 0.5, which only the
    % landing polish evaluates.
    [residual, jacobian, partial] = toys.foldToy(z, epsilon);
    if epsilon == 0.5
        jacobian = sparse(0);
    end
end

function [residual, jacobian, partial] = failsAtHalfToy(identifier, z, epsilon)
    % toys.foldToy, but with an error at exactly epsilon = 0.5, which only the
    % landing polish evaluates.
    if epsilon == 0.5
        error(identifier, 'Simulated failure.');
    end
    [residual, jacobian, partial] = toys.foldToy(z, epsilon);
end
