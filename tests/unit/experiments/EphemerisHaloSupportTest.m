% Copyright (c) 2026 Andrew Binder

classdef EphemerisHaloSupportTest < matlab.unittest.TestCase
    % Tests the experiments/ephemeris_halo support package.
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'), fullfile(root, 'tests', 'support'), ...
                    fullfile(root, 'experiments', 'ephemeris_halo'), ...
                    fullfile(root, 'external', 'ephem_integrator', 'toolbox'), ...
                    fullfile(root, 'external', 'ephem_integrator', 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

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
                        'enforce_cost_limit', 'save_continuation_frames', ...
                        'plot_modes', ...
                        'output_folder'};
            tc.verifyTrue(all(isfield(options, required)));
        end

        function paddedReferenceAnchorsRetainedPatch(tc)
            % The padded reference puts the retained start exactly at the anchor.
            [~, ~, patches, index] = paddedFixture(tc);
            tc.verifyEqual(index, 3);
            tc.verifyEqual(patches.epochs(index), 0.3);
            tc.verifySize(patches.states, [6, 9]);
        end

        function validateResultPassesOnCircularReference(tc)
            % An equilibrium reference passes every independent check.
            [parameters, options, patches] = paddedFixture(tc);
            validate = @ephemerisHaloSupport.validateResult;
            validation = validate(convergedResult(patches), parameters, options);
            tc.verifyTrue(validation.passed);
            tc.verifyLessThan(validation.max_segment_error, 1e-9);
            tc.verifyLessThan(validation.max_frame_error, 1e-9);
            tc.verifySize(validation.segment_state_defect, [6, 8]);
            tc.verifySize(validation.segment_position_m, [1, 8]);
            tc.verifyLessThan(validation.ballistic_position_km, 1e-9);
            tc.verifyLessThan(validation.ballistic_velocity_ms, 1e-6);
        end

        function validateResultFlagsBrokenPatch(tc)
            % A displaced patch fails validation with the expected position defect.
            [parameters, options, patches] = paddedFixture(tc);
            result = convergedResult(patches);
            result.patches.states(1, 2) = result.patches.states(1, 2) + 1e-4;
            validate = @ephemerisHaloSupport.validateResult;
            validation = validate(result, parameters, options);
            tc.verifyFalse(validation.passed);
            tc.verifyGreaterThan(validation.max_segment_error, ...
                                 options.validation_tolerance);
            tc.verifyEqual(validation.segment_position_m(1), 0.1, 'AbsTol', 1e-6);
            tc.verifyEqual(validation.segment_error(1), ...
                           norm(validation.segment_state_defect(:, 1), Inf));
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
            [~, options, patches] = paddedFixture(tc);
            result = convergedResult(patches);
            validate = @ephemerisHaloSupport.validateCost;
            cost = validate(result, patches, options.cost_limit);
            tc.verifyTrue(cost.passed);
            result.path(2).unknowns(1) = result.path(2).unknowns(1) + 0.1;
            cost = validate(result, patches, options.cost_limit);
            tc.verifyFalse(cost.passed);
        end

        function longPaddedReferenceKeepsAnchorAndRevolutionCount(tc)
            % Twelve revolutions keep anchor, count and Kepler times; overflow errors.
            [parameters, mu] = circularEphemerisInputs();
            options = ephemerisHaloSupport.homotopyOptions();
            options.revolutions = 12;
            options.padding_before = 2;
            options.retained_revolutions = 8;
            options.per_revolution = 2;
            halo = equilibriumHalo(mu);
            reference = @ephemerisHaloSupport.paddedReference;
            [patches, index] = reference(halo, 0.08, 0.3, parameters, options);
            tc.verifyEqual(index, 5);
            tc.verifyEqual(patches.epochs(index), 0.3);
            tc.verifySize(patches.states, [6, 25]);
            tc.verifyEqual(patches.kepler_times([1, index, end]), ...
                           [0, 0.16, 0.96], 'AbsTol', 1e-10);
            tc.verifyGreaterThan(min(diff(patches.epochs)), 0);
            options.retained_revolutions = 11;
            tc.verifyError(@() reference(halo, 0.08, 0.3, parameters, options), ...
                           'ephemerisHaloSupport:paddedReference:InvalidPadding');
        end

        function rejectsNonperiodicReference(tc)
            % A state that does not close after one revolution is rejected.
            [parameters, ~] = circularEphemerisInputs();
            options = ephemerisHaloSupport.homotopyOptions();
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            reference = @ephemerisHaloSupport.paddedReference;
            tc.verifyError(@() reference(state, 0.08, 0.3, parameters, options), ...
                           'ephemerisHaloSupport:paddedReference:NonperiodicHalo');
        end

        function propagateMatchesShootingSegment(tc)
            % The demo propagator reaches the end and agrees with propagateSegment.
            [parameters, ~, ~] = syntheticEphemerisInputs();
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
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
            [parameters, options, patches] = paddedFixture(tc);
            result = convergedResult(patches);
            validate = @ephemerisHaloSupport.validateResult;
            validation = validate(result, parameters, options);
            validation.cost = ephemerisHaloSupport.validateCost(result, patches, ...
                                                                options.cost_limit);
            ephemerisHaloSupport.output.plotHomotopy(result, patches, validation, ...
                                                     options, parameters);
            metadata = runMetadata();
            ephemerisHaloSupport.output.writeReport(result, patches, validation, ...
                                                    metadata, options);
            report = fileread(fullfile(options.output_folder, 'report.md'));
            tc.verifySubstring(report, 'patches, dense trajectories');
            tc.verifySubstring(report, '| Segment | End patch | State infinity norm');

            options.enforce_cost_limit = false;
            validation.cost.passed = false;
            ephemerisHaloSupport.output.writeReport(result, patches, validation, ...
                                                    metadata, options);
            report = fileread(fullfile(options.output_folder, 'report.md'));
            tc.verifySubstring(report, 'cost is a benchmark, not a gate');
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
            [parameters, options, patches] = paddedFixture(tc);
            snapshot = patches;
            snapshot.states(4:6, :) = repmat([0.01; 0.02; 0.03], 1, 9);
            plot_step = @ephemerisHaloSupport.output.plotContinuationStep;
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
            [parameters, mu] = circularEphemerisInputs();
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
            rhs = @(~, x) [x(4:6); coa.orbit.cr3bp(x, mu)];
            solution = ode113(rhs, [0, period / 2], halo, ...
                              odeset('RelTol', 1e-13, 'AbsTol', 1e-13));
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
            [~, options, patches] = paddedFixture(tc);
            result = convergedResult(patches);
            result.converged = false;
            result.reason = 'synthetic stall';
            metadata = runMetadata();
            save(fullfile(options.output_folder, 'continuation.mat'), ...
                 'result', 'metadata');
            problem = MException('test:Stall', 'Synthetic continuation stopped.');
            ephemerisHaloSupport.output.writeFailureReport(problem, options);
            report = fileread(fullfile(options.output_folder, 'report.md'));
            tc.verifySubstring(report, 'Step 10 did not pass');
            tc.verifySubstring(report, 'synthetic stall');
            tc.verifyTrue(isfile(fullfile(options.output_folder, 'partial-path.png')));
        end

    end
end

function halo = equilibriumHalo(mu)
    % The collinear point between the primaries, a trivially periodic reference.
    x = fzero(@(value) collinearAcceleration(value, mu), [0.7, 0.85]);
    halo = [x; 0; 0; 0; 0; 0];
end

function value = collinearAcceleration(x, mu)
    % x-acceleration of a resting particle on the x-axis, zero at a collinear point.
    acceleration = coa.orbit.cr3bp([x; 0; 0; 0; 0; 0], mu);
    value = acceleration(1);
end

function [parameters, options, patches, index] = paddedFixture(tc)
    % Circular fixture in unit scales, a two-patch-per-revolution padded
    % equilibrium reference retained from tau = 0.3, and a temporary run folder.
    [parameters, mu] = circularEphemerisInputs();
    scales = struct('length', 1, 'time', 1, 'origin_et', 0);
    parameters.force.scales = scales;
    parameters.ephemeris.scales = scales;
    options = ephemerisHaloSupport.homotopyOptions();
    options.length_scale = 1;
    options.time_scale = 1;
    options.per_revolution = 2;
    options.samples_per_segment = 8;
    options.output_folder = tempname;
    mkdir(options.output_folder);
    tc.addTeardown(@rmdir, options.output_folder, 's');
    [patches, index] = ephemerisHaloSupport.paddedReference(equilibriumHalo(mu), ...
                                                            0.08, 0.3, ...
                                                            parameters, options);
end

function result = convergedResult(patches)
    % A two-point continuation result that stays at the reference patches.
    variables = coa.shooting.packVariables(patches);
    result = struct('converged', true, 'patches', patches, ...
                    'reason', 'target reached');
    result.path = [struct('epsilon', 0, 'unknowns', variables), ...
                   struct('epsilon', 1, 'unknowns', variables)];
    result.options = struct('weights', speye(numel(variables)), ...
                            'residual_tolerance', 1e-11, 'step_tolerance', 1e-10);
    result.log = struct2table(struct('attempt', 1, 'step', 0.1, 'epsilon', 1, ...
                                     'accepted', true, 'residual_evaluations', 2));
end

function metadata = runMetadata()
    % Run metadata with placeholder revisions and file names.
    metadata = struct('perigee_tau', 0.3, 'perigee_et', 0, ...
                      'elapsed_seconds', 1, 'coa_revision', 'test', ...
                      'emframe_revision', 'test', 'coa_dirty', false, ...
                      'emframe_dirty', false, 'header_file', 'header', ...
                      'records_file', 'records', 'mu', 0.01);
end
