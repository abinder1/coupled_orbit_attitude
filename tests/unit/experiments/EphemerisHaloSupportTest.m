% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        EphemerisHaloSupportTest < matlab.unittest.TestCase
    % Tests for ephemerisHaloSupport, the experiments/ephemeris_halo support
    % package.
    methods (Test)

        function optionsContainRequiredExperimentSettings(tc)
            % The default options carry every field the experiment reads.
            options = ephemerisHaloSupport.homotopyOptions();
            required = {'config_path', 'search_start_et', 'length_scale', ...
                        'time_scale', 'halo_state', 'period_guess', ...
                        'revolutions', 'per_revolution', 'retained_revolutions', ...
                        'epoch_margin_days', 'residual_tolerance', 'step_tolerance', ...
                        'continuation', 'segment', ...
                        'validation_ode', 'validation_tolerance', 'cost_limit', ...
                        'enforce_cost_limit', 'enforce_frame_check', ...
                        'save_continuation_frames', ...
                        'plot_modes', ...
                        'output_folder'};
            tc.verifyTrue(all(isfield(options, required)));
        end

        function paddedReferenceAnchorsRetainedPatch(tc)
            % The padded reference puts the retained start exactly at the anchor.
            [~, ~, patches, retained_index] = haloInputs.padded(tc);
            tc.verifyEqual(retained_index, 3);
            tc.verifyEqual(patches.epochs(retained_index), 0.3);
            tc.verifySize(patches.states, [6, 9]);
        end

        function repositoryStateReadsThisCheckout(tc)
            % The revision is a bare commit hash, even when cmd.exe warns
            % about a UNC current folder (MATLAB on Windows, repo in WSL).
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            [revision, dirty] = ephemerisHaloSupport.repositoryState(root);
            tc.verifyMatches(revision, '^[0-9a-f]{40}$');
            tc.verifyClass(dirty, 'logical');
        end

        function validateCostChecksEveryPathPoint(tc)
            % The weighted cost passes at the reference and fails past the limit.
            [~, options, patches] = haloInputs.padded(tc);
            result = haloInputs.convergedResult(patches);
            validate = @ephemerisHaloSupport.validateCost;
            cost = validate(result, patches, options.cost_limit);
            tc.verifyTrue(cost.passed);
            result.path(2).unknowns(1) = result.path(2).unknowns(1) + 0.1;
            cost = validate(result, patches, options.cost_limit);
            tc.verifyFalse(cost.passed);
        end

        function longPaddedReferenceKeepsAnchorAndRevolutionCount(tc)
            % Twelve revolutions keep anchor, count and Kepler times; overflow errors.
            [parameters, mu] = testInputs.circularEphemerisInputs();
            options = ephemerisHaloSupport.homotopyOptions();
            options.revolutions = 12;
            options.padding_before = 2;
            options.retained_revolutions = 8;
            options.per_revolution = 2;
            halo = haloInputs.equilibrium(mu);
            reference = @ephemerisHaloSupport.paddedReference;
            [patches, retained_index] = reference(halo, 0.08, 0.3, parameters, options);
            tc.verifyEqual(retained_index, 5);
            tc.verifyEqual(patches.epochs(retained_index), 0.3);
            tc.verifySize(patches.states, [6, 25]);
            tc.verifyEqual(patches.kepler_times([1, retained_index, end]), ...
                           [0, 0.16, 0.96], 'AbsTol', 1e-10);
            tc.verifyGreaterThan(min(diff(patches.epochs)), 0);
            options.retained_revolutions = 11;
            tc.verifyError(@() reference(halo, 0.08, 0.3, parameters, options), ...
                           'ephemerisHaloSupport:paddedReference:InvalidPadding');
        end

        function rejectsNonperiodicReference(tc)
            % A state that does not close after one revolution is rejected.
            [parameters, ~] = testInputs.circularEphemerisInputs();
            options = ephemerisHaloSupport.homotopyOptions();
            state = testInputs.cislunarState();
            reference = @ephemerisHaloSupport.paddedReference;
            tc.verifyError(@() reference(state, 0.08, 0.3, parameters, options), ...
                           'ephemerisHaloSupport:paddedReference:NonperiodicHalo');
        end

        function propagateMatchesShootingSegment(tc)
            % The demo propagator reaches the end and agrees with propagateSegment.
            [parameters, ~, ~] = testInputs.syntheticEphemerisInputs();
            state = testInputs.cislunarState();
            options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
            solution = ephemerisHaloSupport.propagate([0.1, 0.3], state, 0.5, ...
                                                      parameters, options);
            segment = coa.shooting.propagateSegment(0.1, 0.2, state, 0.5, parameters);
            tc.verifyEqual(solution.x(end), 0.3);
            tc.verifyEqual(solution.y(:, end), segment.final_state, 'AbsTol', 1e-9);
        end

    end

    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function reportAndPlotsWriteRunFiles(tc)
            % The report states the cost mode and every figure file is written.
            [parameters, options, patches] = haloInputs.padded(tc);
            result = haloInputs.convergedResult(patches);
            validate = @ephemerisHaloSupport.validateResult;
            validation = validate(result, parameters, options);
            validation.cost = ephemerisHaloSupport.validateCost(result, patches, ...
                                                                options.cost_limit);
            ephemerisHaloSupport.plots.plotHomotopy(result, patches, validation, ...
                                                    options, parameters);
            metadata = runMetadata();
            ephemerisHaloSupport.reports.writeReport(result, patches, validation, ...
                                                     metadata, options);
            report = fileread(fullfile(options.output_folder, 'report.md'));
            tc.verifySubstring(report, 'patches, dense trajectories');
            tc.verifySubstring(report, '| Segment | End patch | State infinity norm');
            tc.verifySubstring(report, '(solver infinity norm; gate)');
            tc.verifyFalse(contains(report, 'not a gate'));

            options.enforce_cost_limit = false;
            options.enforce_frame_check = false;
            options.continuation.landing_tolerance = 2e-8;
            validation.cost.passed = false;
            ephemerisHaloSupport.reports.writeReport(result, patches, validation, ...
                                                     metadata, options);
            report = fileread(fullfile(options.output_folder, 'report.md'));
            tc.verifySubstring(report, 'cost is a benchmark, not a gate');
            tc.verifySubstring(report, 'frame cross-check is reported, not a gate');
            tc.verifySubstring(report, 'unstable multiplier is about 267');
            tc.verifySubstring(report, 'tolerance at epsilon 1: 2.000e-08');
            tc.verifySubstring(report, 'Overall validation: **true**');
            names = {'path.png', 'geometry.png', 'validation.png', 'path.pdf', ...
                     'geometry.pdf', 'validation.pdf', 'patch-defects.png', ...
                     'patch-defects.pdf', 'report.md'};
            for k = 1:numel(names)
                tc.verifyTrue(isfile(fullfile(options.output_folder, names{k})));
            end
        end

        function plotContinuationStepSavesFrames(tc)
            % Reference and accepted-attempt frames save images and patch data.
            [parameters, options, patches] = haloInputs.padded(tc);
            snapshot = patches;
            snapshot.states(4:6, :) = repmat([0.01; 0.02; 0.03], 1, 9);
            plot_step = @ephemerisHaloSupport.plots.plotContinuationStep;
            plot_step(snapshot, snapshot, 0, 0, options, parameters);
            modified = snapshot;
            modified.states(1, 2) = modified.states(1, 2) + 1e-4;
            plot_step(modified, snapshot, 0.5, 2, options, parameters);
            frame_folder = fullfile(options.output_folder, 'continuation-frames');
            tc.verifyTrue(isfile(fullfile(frame_folder, 'attempt-0000.png')));
            tc.verifyTrue(isfile(fullfile(frame_folder, 'attempt-0002.png')));
            frame = load(fullfile(frame_folder, 'attempt-0002.mat'));
            tc.verifyEqual(frame.epsilon, 0.5);
            tc.verifyEqual(frame.patches, modified);
            tc.verifyGreaterThan(frame.position_m(1), 0);
        end

        function longReferenceStacksPeriodicHaloWithoutDrift(tc)
            % Stacked revolutions repeat the halo and meet epsilon-zero continuity.
            [parameters, mu] = testInputs.circularEphemerisInputs();
            options = ephemerisHaloSupport.homotopyOptions();
            [halo, period] = coa.orbit.correctHalo(options.halo_state, ...
                                                   options.period_guess, mu);
            options.revolutions = 12;
            options.padding_before = 2;
            options.retained_revolutions = 8;
            options.per_revolution = 2;
            patches = ephemerisHaloSupport.paddedReference(halo, period, 0.3, ...
                                                           parameters, options);
            tc.verifyEqual(patches.states(:, 1:2:end), repmat(halo, 1, 13), ...
                           'AbsTol', 1e-10);
            solution = cr3bpReferenceSolution(halo, mu, period / 2);
            midpoint = solution.y(:, end);
            tc.verifyEqual(patches.states(:, 2:2:end), repmat(midpoint, 1, 12), ...
                           'AbsTol', 1e-8);
            variables = coa.shooting.packVariables(patches);
            problem = struct('template', patches, 'parameters', parameters);
            constraints = coa.shooting.continuityConstraints(variables, 0, problem);
            tc.verifyLessThan(norm(constraints, Inf), 1e-8);
        end

        function failureReportSummarizesSavedAttempts(tc)
            % An incomplete run reports its last attempts and a partial plot.
            [~, options, patches] = haloInputs.padded(tc);
            result = haloInputs.convergedResult(patches);
            result.converged = false;
            result.reason = 'synthetic stall';
            metadata = runMetadata();
            save(fullfile(options.output_folder, 'continuation.mat'), ...
                 'result', 'metadata');
            problem = MException('test:Stall', 'Synthetic continuation stopped.');
            ephemerisHaloSupport.reports.writeFailureReport(problem, options);
            report = fileread(fullfile(options.output_folder, 'report.md'));
            tc.verifySubstring(report, 'The perigee run did not pass');
            tc.verifySubstring(report, 'synthetic stall');
            tc.verifyTrue(isfile(fullfile(options.output_folder, 'partial-path.png')));
        end

    end
end

function metadata = runMetadata()
    % Run metadata with placeholder revisions and file names.
    metadata = struct('perigee_tau', 0.3, 'perigee_et', 0, ...
                      'elapsed_seconds', 1, 'coa_revision', 'test', ...
                      'emframe_revision', 'test', 'coa_dirty', false, ...
                      'emframe_dirty', false, 'header_file', 'header', ...
                      'records_file', 'records', 'mu', 0.01);
end
