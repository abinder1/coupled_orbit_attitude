% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        ContinueHomotopyTest < matlab.unittest.TestCase
    % Tests for coa.shooting.continueHomotopy, the continuation assembled from
    % eq:hh-cost through eq:hh-arclength.
    methods (Test)

        function shortCircularReferenceComparesAdaptiveAndFixed(tc)
            % Fixed and adaptive continuation both reach epsilon = 1 on a short circular
            % reference.
            [parameters, ~] = testInputs.circularEphemerisInputs();
            state = testInputs.cislunarState();
            patches = coa.shooting.discretizeReference(state, 0.08, 1, 2, 0, ...
                                                       parameters);
            reference = coa.shooting.packVariables(patches);
            segment = struct('ode', odeset('RelTol', 1e-10, 'AbsTol', 1e-10));
            fixed = struct('step_control', 'fixed', 'initial_step', 0.2);
            adaptive = struct();
            results = cell(1, 2);
            continuation_options = {fixed, adaptive};
            labels = {'fixed', 'adaptive'};
            for k = 1:2
                fprintf('Short circular fixture: %s continuation\n', labels{k});
                started = tic;
                continuation_options{k}.progress_fn = ...
                    @(event) reportProgress(event, started);
                continue_homotopy = @coa.shooting.continueHomotopy;
                results{k} = continue_homotopy(patches, parameters, ...
                                               'segment', segment, ...
                                               'continuation', continuation_options{k});
                tc.assertTrue(results{k}.converged, results{k}.reason);
                tc.verifyEqual(results{k}.path(end).epsilon, 1);
                unknowns = [results{k}.path.unknowns];
                tc.verifyLessThan(max(abs(unknowns(1:numel(reference), :) - ...
                                          reference), [], 'all'), 1e-9);
                fprintf(['%d accepted, %d rejected, ', ...
                         '%d attempt residual evaluations\n'], ...
                        numel(results{k}.path) - 1, sum(~results{k}.log.accepted), ...
                        sum(results{k}.log.residual_evaluations));
            end
        end

        function invalidReferenceFailsStartGate(tc)
            % A reference that breaks continuity fails the one-iteration start gate.
            [parameters, ~] = testInputs.circularEphemerisInputs();
            state = testInputs.cislunarState();
            patches = coa.shooting.discretizeReference(state, 0.08, 1, 2, 0, ...
                                                       parameters);
            patches.states(1, 2) = patches.states(1, 2) + 0.01;
            tc.verifyError(@() coa.shooting.continueHomotopy(patches, parameters), ...
                           'coa:shooting:continueHomotopy:BadReference');
        end

        function rejectsContinuationOptionsItSets(tc)
            % The KKT problem fixes the metric, target and tolerances itself.
            [parameters, ~] = testInputs.circularEphemerisInputs();
            state = testInputs.cislunarState();
            patches = coa.shooting.discretizeReference(state, 0.08, 1, 2, 0, ...
                                                       parameters);
            continuation = struct('target', 2);
            tc.verifyError(@() coa.shooting.continueHomotopy(patches, parameters, ...
                                                             'continuation', ...
                                                             continuation), ...
                           'coa:shooting:continueHomotopy:InvalidOptions');
        end

        function reportsIncompleteContinuation(tc)
            % Running out of steps returns converged = false with the reason, not an
            % error.
            [parameters, ~] = testInputs.circularEphemerisInputs();
            state = testInputs.cislunarState();
            patches = coa.shooting.discretizeReference(state, 0.08, 1, 2, 0, ...
                                                       parameters);
            result = coa.shooting.continueHomotopy(patches, parameters, ...
                                                   'continuation', ...
                                                   struct('max_steps', 1));
            tc.verifyFalse(result.converged);
            tc.verifyEqual(result.reason, 'maximum steps reached');
            tc.verifyEqual(numel(result.path), 2);
            tc.verifyLessThan(result.path(end).epsilon, 1);
            tc.verifyEqual(height(result.log), 1);
        end

    end

    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function circularHaloRemainsAtReference(tc)
            % On the circular fixture the halo does not move as epsilon goes to 1, for
            % fixed and adaptive steps.
            fprintf('Preparing the one-revolution circular continuation test...\n');
            [parameters, mu] = testInputs.circularEphemerisInputs();
            config = coa.sim.ScenarioConfig();
            [halo, period] = coa.orbit.correctHalo(config.halo_state, ...
                                                   config.halo_period, mu);
            revolutions = 1;
            per_revolution = 3;
            start_time = 0;
            patches = coa.shooting.discretizeReference(halo, period, revolutions, ...
                                                       per_revolution, start_time, ...
                                                       parameters);
            reference = coa.shooting.packVariables(patches);
            started = tic;
            % The final continuity check below uses the stricter defaults.
            segment = struct('ode', odeset('RelTol', 1e-10, 'AbsTol', 1e-10));
            progress_fn = @(event) reportProgress(event, started);
            continuation = struct('step_control', 'fixed', ...
                                  'initial_step', 0.2, 'max_steps', 10, ...
                                  'progress_fn', progress_fn);
            result = coa.shooting.continueHomotopy(patches, parameters, ...
                                                   'segment', segment, ...
                                                   'continuation', continuation);
            tc.assertTrue(result.converged, result.reason);
            tc.verifyEqual(size(patches.states, 2), 4);
            tc.verifyLessThanOrEqual(numel(result.path) - 1, 10);
            tc.verifyEqual(result.path(end).epsilon, 1);
            unknowns = [result.path.unknowns];
            difference = unknowns(1:numel(reference), :) - reference;
            tc.verifyLessThan(max(abs(difference), [], 'all'), 1e-9);
            tc.verifyLessThanOrEqual(result.start_correction.iterations, 1);
            tc.verifyTrue(issparse(result.options.weights));
            tc.verifyEqual(full(diag(result.options.weights)), ...
                           [ones(24, 1); zeros(3, 1); 1e-3 * ones(3, 1)]);
            % The multipliers, seven per segment, stay out of the metric.
            tc.verifyEqual(result.options.continuation.metric_mask, ...
                           [true(numel(reference), 1); ...
                            false(7 * (size(patches.states, 2) - 1), 1)]);
            final_variables = coa.shooting.packVariables(result.patches);
            tc.verifyEqual(final_variables, unknowns(1:numel(reference), end));
            tc.verifyEqual(result.multipliers, unknowns(numel(reference) + 1:end, end));
            problem = struct('template', patches, 'parameters', parameters);
            constraints = coa.shooting.continuityConstraints(final_variables, 1, ...
                                                             problem);
            tc.verifyLessThan(norm(constraints, Inf), 1e-10);

            fprintf('Comparing adaptive control on the same halo reference...\n');
            started = tic;
            continuation.step_control = 'adaptive';
            continuation.progress_fn = @(event) reportProgress(event, started);
            adaptive = coa.shooting.continueHomotopy(patches, parameters, ...
                                                     'segment', segment, ...
                                                     'continuation', continuation);
            tc.assertTrue(adaptive.converged, adaptive.reason);
            tc.verifyEqual(adaptive.path(end).epsilon, 1);
            adaptive_unknowns = [adaptive.path.unknowns];
            tc.verifyLessThan(max(abs(adaptive_unknowns(1:numel(reference), :) - ...
                                      reference), [], 'all'), 1e-9);
            adaptive_final = coa.shooting.packVariables(adaptive.patches);
            constraints = coa.shooting.continuityConstraints(adaptive_final, 1, ...
                                                             problem);
            tc.verifyLessThan(norm(constraints, Inf), 1e-10);
            fprintf(['Full halo fixture: fixed %d accepted / %d evaluations; ', ...
                     'adaptive %d accepted / %d evaluations\n'], ...
                    numel(result.path) - 1, sum(result.log.residual_evaluations), ...
                    numel(adaptive.path) - 1, sum(adaptive.log.residual_evaluations));
        end

        function fixedEpochRemainsAnchoredThroughContinuation(tc)
            % eq:hh-epoch-anchor holds the epoch on the whole path with one multiplier.
            [parameters, ~, ~] = testInputs.syntheticEphemerisInputs();
            state = testInputs.cislunarState();
            patches = coa.shooting.discretizeReference(state, 0.04, 1, 2, ...
                                                       0.1, parameters);
            continuation = struct('initial_step', 0.2, 'max_steps', 30);
            segment = struct('ode', odeset('RelTol', 1e-10, 'AbsTol', 1e-10));
            continue_homotopy = @coa.shooting.continueHomotopy;
            result = continue_homotopy(patches, parameters, 'fixed_epoch_index', 2, ...
                                       'continuation', continuation, ...
                                       'segment', segment);
            tc.assertTrue(result.converged, result.reason);
            variables = coa.shooting.packVariables(patches);
            column = 7 * size(patches.states, 2);
            unknowns = [result.path.unknowns];
            tc.verifyEqual(unknowns(column, :), ...
                           patches.epochs(2) * ones(1, numel(result.path)), ...
                           'AbsTol', 1e-10);
            % One multiplier per continuity row (seven per segment), plus one
            % for the epoch anchor.
            multiplier_count = 7 * (size(patches.states, 2) - 1) + 1;
            tc.verifyEqual(numel(result.multipliers), multiplier_count);
            tc.verifyEqual(size(unknowns, 1), numel(variables) + multiplier_count);
            tc.verifyError(@() continue_homotopy(patches, parameters, ...
                                                 'fixed_epoch_index', 1), ...
                           'MATLAB:continueHomotopy:notGreaterEqual');
        end

    end
end

function reportProgress(event, started)
    % Print each attempt with a remaining-time estimate from the epsilon progress.
    elapsed = toc(started);
    if event.accepted
        progress = min(1, max(event.epsilon, eps));
        remaining = (1 - progress) * elapsed / progress;
        fprintf(['Circular test: attempt %d, epsilon %.6f, elapsed %.0fs, ', ...
                 'estimated remaining %.0fs\n'], ...
                event.attempt, event.epsilon, elapsed, remaining);
    else
        fprintf('Circular test: attempt %d rejected: %s\n', ...
                event.attempt, event.reason);
    end
    drawnow;
end
