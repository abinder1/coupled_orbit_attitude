% Copyright (c) 2026 Andrew Binder

classdef PseudoArclengthTest < matlab.unittest.TestCase
    % Tests eq:hh-tangent and eq:hh-arclength.
    properties
        progress_events = {}
    end

    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function traversesFoldAndLandsOnDescendingBranch(tc)
            options = struct('target', -1);
            [path, log, info] = coa.shooting.pseudoArclength(@foldToy, 0, 0, options);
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
            options = struct('metric_mask', [true; false]);
            [path, log, info] = ...
                coa.shooting.pseudoArclength(@linearToy, [0; 0], 0, options);
            tc.verifyTrue(info.converged, info.reason);
            tc.verifyEqual(path(1).tangent, [2; 50; 1] / sqrt(5), 'AbsTol', 1e-12);
            tc.verifyEqual(path(end).epsilon, 1);
            tc.verifyEqual(path(end).unknowns, [2; 50], 'AbsTol', 1e-11);
            tc.verifyTrue(log.landing(end));
            tc.verifyLessThanOrEqual(path(end).step, 0.02);
        end

        function landingDetectsCorrectedCrossing(tc)
            options = struct('target', -1);
            [reference, ~, info] = ...
                coa.shooting.pseudoArclength(@foldToy, 0, 0, options);
            tc.assertTrue(info.converged);
            index = find([reference.epsilon] < -0.1, 1);
            previous = reference(index - 1);
            predicted = previous.epsilon + 0.02 * previous.tangent(end);
            options.target = (predicted + reference(index).epsilon) / 2;
            options.max_steps = 400;
            [path, log, info] = coa.shooting.pseudoArclength(@foldToy, 0, 0, options);
            tc.verifyTrue(info.converged, info.reason);
            if info.converged
                tc.verifyEqual(path(end).epsilon, options.target);
                tc.verifyTrue(any(log.reason == "target crossing refinement"));
                tc.verifyEqual(log.attempt, (1:height(log)).');
            end
        end

        function failedCorrectorIsLoggedAndStops(tc)
            options = struct('target', -1, 'initial_step', 0.3, ...
                             'max_corrector_iterations', 1);
            [path, log, info] = coa.shooting.pseudoArclength(@foldToy, 0, 0, options);
            tc.verifyFalse(info.converged);
            tc.verifyEqual(info.reason, 'maximum corrector iterations reached');
            tc.verifyEqual(numel(path), 1);
            tc.verifyEqual(height(log), 1);
            tc.verifyFalse(log.accepted(1));
            tc.verifyEqual(log.reason(1), string(info.reason));
        end

        function maximumStepsStopsWithoutClaimingSuccess(tc)
            options = struct('max_steps', 2);
            [path, log, info] = ...
                coa.shooting.pseudoArclength(@linearToy, [0; 0], 0, options);
            tc.verifyFalse(info.converged);
            tc.verifyEqual(info.reason, 'maximum steps reached');
            tc.verifyEqual(numel(path), 3);
            tc.verifyEqual(height(log), 2);
        end

        function rejectsBadInitialPoint(tc)
            tc.verifyError(@() coa.shooting.pseudoArclength(@foldToy, 0.1, 0), ...
                           'coa:shooting:pseudoArclength:BadInitialPoint');
        end

        function failureWithoutInfoRaisesWarning(tc)
            options = struct('max_steps', 1);
            tc.verifyWarning(@() coa.shooting.pseudoArclength(@linearToy, ...
                                                              [0; 0], 0, options), ...
                             'coa:shooting:pseudoArclength:NotConverged');
        end

        function rejectsSingularInitialTangent(tc)
            tc.verifyError(@() coa.shooting.pseudoArclength(@foldToy, 0.5, 1), ...
                           'coa:shooting:pseudoArclength:BadInitialTangent');
        end

        function progressCallbackReceivesAcceptedAndFailedAttempts(tc)
            options = struct('metric_mask', [true; false], 'initial_step', 0.3, ...
                             'progress_fn', @(event) recordEvent(tc, event));
            [~, log, info] = ...
                coa.shooting.pseudoArclength(@linearToy, [0; 0], 0, options);
            tc.assertTrue(info.converged);
            tc.verifyEqual(numel(tc.progress_events), height(log));
            tc.verifyTrue(all(cellfun(@(event) event.accepted, tc.progress_events)));
            tc.verifyEqual(tc.progress_events{end}.epsilon, 1);
            tc.verifyTrue(tc.progress_events{end}.landing);

            tc.progress_events = {};
            options = struct('target', -1, 'initial_step', 0.3, ...
                             'max_corrector_iterations', 1, ...
                             'progress_fn', @(event) recordEvent(tc, event));
            [~, ~, info] = coa.shooting.pseudoArclength(@foldToy, 0, 0, options);
            tc.verifyFalse(info.converged);
            tc.verifyEqual(numel(tc.progress_events), 1);
            tc.verifyFalse(tc.progress_events{1}.accepted);
            tc.verifyEqual(tc.progress_events{1}.reason, string(info.reason));
        end

    end
end

function recordEvent(tc, event)
    tc.progress_events{end + 1} = event;
end

function [residual, jacobian, partial] = foldToy(z, epsilon)
    residual = epsilon - 4 * z * (1 - z);
    jacobian = sparse(-4 + 8 * z);
    partial = 1;
end

function [residual, jacobian, partial] = linearToy(z, epsilon)
    residual = z - [2; 50] * epsilon;
    jacobian = speye(2);
    partial = [-2; -50];
end
