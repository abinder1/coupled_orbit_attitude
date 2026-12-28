% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        CompiledCodeTest < matlab.unittest.TestCase
    % Tests for coa.compiled: the compiled integrations give what their MATLAB
    % source gives, and the parts around them. The comparisons are skipped
    % where coa.compiled.build has not run on the present source.

    properties (Constant)
        % The solver tolerance of the comparisons.
        tolerance = 1e-10

        % Compiled code orders sums differently. An integration carries that
        % rounding along, to 3e-14 of the largest entry here; a hundredth of the
        % solver tolerance leaves room for another compiler, and still shows a
        % step or a rate that differs.
        integrated = 1e-12

        % These integrate nothing, so a few roundings are all that may differ.
        direct_kernels = ["truthRate", "reportingMaps", "embInertialStates"]
        direct = 10 * eps
    end

    methods (Test)

        function everyKernelHasInputTypesAndSource(tc)
            % A name in the list without its file or its input types would only
            % fail inside a build.
            folder = fileparts(which('coa.compiled.kernel.truthStates'));
            [~, files] = fileparts({dir(fullfile(folder, '*.m')).name});
            tc.verifyEqual(sort(string(files)), sort(coa.compiled.kernelNames()));
        end

        function longRunsStopWithoutCurrentCompiledCode(tc)
            % A long run must not be slow by oversight: it stops, unless the user
            % allowed it or there is no MATLAB Coder to compile with.
            import matlab.unittest.fixtures.EnvironmentVariableFixture
            tc.applyFixture(EnvironmentVariableFixture("COA_ALLOW_UNCOMPILED", "1"));
            tc.verifyWarningFree(@() coa.compiled.requireCurrent());

            tc.applyFixture(EnvironmentVariableFixture("COA_ALLOW_UNCOMPILED", ""));
            has_coder = license('test', 'MATLAB_Coder') && ~isempty(which('codegen'));
            if has_coder && ~coa.compiled.isCurrent()
                tc.verifyError(@() coa.compiled.requireCurrent(), ...
                               'coa:compiled:requireCurrent:NotCurrent');
            else
                tc.verifyWarningFree(@() coa.compiled.requireCurrent());
            end
        end

        function sourceStampSeesEveryCompiledFile(tc)
            % Compiled code may only run while this stamp is unchanged, so it must
            % hold the size and time of files from every part that is compiled.
            stamp = coa.compiled.sourceStamp();
            for name = ["coa.compiled.kernel.truthStates", "coa.frame.scales", ...
                        "coa.sim.internal.truth.truthRate", ...
                        "emframe.parametersAtEpoch"]
                file = dir(which(name));
                match = strcmp(stamp.names, file.name) & ...
                        stamp.bytes == file.bytes & stamp.times == file.datenum;
                tc.verifyTrue(any(match), name);
            end
        end

        function sampledStatesMatchTheSolversOwnInterpolant(tc)
            % With two times or more, forward or backward, the samples are those
            % deval gives for the same integration.
            options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
            rhs = @(time, state) [state(2); -state(1) * (1 + 0.1 * time)];
            for times = {[0, 3], [0, 0.7, 3], [2, 1.5, -1]}
                samples = coa.compiled.sampleToEnd(rhs, times{1}, [1; 0], options);
                solution = coa.util.integrateToEnd(rhs, times{1}([1, end]), ...
                                                   [1; 0], options);
                tc.verifyEqual(samples, deval(solution, times{1}), ...
                               'AbsTol', 100 * eps, 'States of order 1.');
            end
        end

        function rejectsSolverOptionsItWouldIgnore(tc)
            % Only the two tolerances reach a compiled integration.
            tolerances = coa.compiled.odeTolerances(odeset('RelTol', 1e-5));
            tc.verifyEqual(tolerances, struct('relative', 1e-5, 'absolute', 1e-6));
            tc.verifyError(@() coa.compiled.odeTolerances(odeset('MaxStep', 1)), ...
                           'coa:compiled:odeTolerances:UnsupportedOption');
        end

        function handBuiltDynamicsRunInMatlab(tc)
            % An ephemeris made of queries has no plain numbers to compile.
            parameters = testInputs.circularEphemerisInputs();
            run = coa.compiled.pick("pulsatingStates", {parameters});
            tc.verifyEqual(func2str(run), 'coa.compiled.kernel.pulsatingStates');
        end

        function halfCovarianceKeepsEveryEntry(tc)
            % Packing the upper triangle and unpacking it gives P back.
            root = reshape(sin(1:324), 18, 18);
            packed = coa.filter.packStateCovariance((1:18)', root + root');
            half = coa.sim.internal.estimate.packHalf(packed);
            [state, covariance] = coa.sim.internal.estimate.unpackHalf(half);
            tc.verifySize(half, [189, 1]);
            tc.verifyEqual(coa.filter.packStateCovariance(state, covariance), packed);
        end

        function compiledIntegrationsMatchTheirSource(tc)
            % Every free-body and truth integration, compiled and not.
            tc.assumeTrue(coa.compiled.isCurrent(), 'The compiled code is not built.');
            [parameters, config] = testInputs.syntheticScenarioInputs();
            plain = coa.compiled.plainParameters(parameters);
            tolerances = struct('relative', tc.tolerance, 'absolute', tc.tolerance);
            times = linspace(0, config.duration, 4);
            body = testInputs.cislunarState();
            truth = coa.sim.internal.initial.makeInitialState(config, parameters);
            tether = coa.sim.internal.truth.tetherModel(config);
            mu = coa.orbit.jplMassRatio();
            cases = {"truthStates", {times, truth, tether, plain, tolerances}; ...
                     "truthRate", {times(2), truth, tether, plain}; ...
                     "pulsatingStates", {times, body, plain, tolerances}; ...
                     "inertialStates", {times, body, plain, tolerances}; ...
                     "keplerStates", {times, [body; 0], plain, tolerances}; ...
                     "keplerLeg", {times([1, end]), [body; 0], times(2), plain, ...
                                   tolerances}; ...
                     "cr3bpStates", {times, body, mu, tolerances}; ...
                     "embInertialStates", {times, repmat(body, 1, 4), plain}; ...
                     "reportingMaps", {times, plain}};
            for k = 1:size(cases, 1)
                [name, inputs] = cases{k, :};
                source = coa.compiled.kernel.(name)(inputs{:});
                relative = tc.integrated;
                if ismember(name, tc.direct_kernels)
                    relative = tc.direct;
                end
                tc.verifyEqual(coa.compiled.mex.(name)(inputs{:}), source, ...
                               'AbsTol', relative * max(abs(source), [], 'all'), name);
            end
            segment = {times([1, end]), body, 0.5, plain, tolerances};
            compiled = coa.compiled.mex.homotopySegment(segment{:});
            source = coa.compiled.kernel.homotopySegment(segment{:});
            for field = string(fieldnames(source))'
                largest = max(abs(source.(field)), [], 'all');
                tc.verifyEqual(compiled.(field), source.(field), ...
                               'AbsTol', tc.integrated * largest, field);
            end
        end

        function compiledTrialsMatchTheirSource(tc)
            % A whole filter run, alone and among others, compiled and not.
            tc.assumeTrue(coa.compiled.isCurrent(), 'The compiled code is not built.');
            [inputs, initial, starts, draws] = trialInputs();
            covariance = initial.covariance;
            trial_inputs = {inputs, starts, covariance, draws};
            [compiled, plain] = coa.compiled.pick("filterTrials", trial_inputs);
            actual = compiled(plain{:});
            expected = coa.compiled.kernel.filterTrials(trial_inputs{:});
            for n = 1:size(starts, 2)
                for k = 1:numel(inputs.times)
                    tc.verifySameEstimate(actual.errors(:, k, n), ...
                                          actual.covariances(:, :, k, n), ...
                                          expected.errors(:, k, n), ...
                                          expected.covariances(:, :, k, n));
                end
            end
            tc.verifyEqual(actual.converged, expected.converged);

            start = coa.filter.packStateCovariance(starts(:, 1), covariance);
            [~, samples, final] = coa.compiled.mex.filterPass(plain{1}, start, ...
                                                              draws(:, :, 1));
            [~, source_samples, source_final] = ...
                coa.compiled.kernel.filterPass(inputs, start, draws(:, :, 1));
            actual = [reshape(samples, 342, []), final];
            expected = [reshape(source_samples, 342, []), source_final];
            for k = 1:size(expected, 2)
                [state, covariance] = coa.filter.unpackStateCovariance(actual(:, k));
                [source_state, source_covariance] = ...
                    coa.filter.unpackStateCovariance(expected(:, k));
                tc.verifySameEstimate(state, covariance, source_state, ...
                                      source_covariance);
            end
        end

        function trialsDoNotDependOnTheirNeighbors(tc)
            % A trial run beside others, on several cores when compiled, must give
            % the same numbers as when it runs alone.
            [inputs, initial, starts, draws] = trialInputs();
            count = size(starts, 2);
            trials = @(chosen) coa.compiled.call("filterTrials", inputs, ...
                                                 starts(:, chosen), ...
                                                 initial.covariance, ...
                                                 draws(:, :, chosen));
            together = trials(1:count);
            for n = 1:count
                alone = trials(n);
                tc.verifyEqual(together.errors(:, :, n), alone.errors);
                tc.verifyEqual(together.covariances(:, :, :, n), alone.covariances);
                tc.verifyEqual(together.final_states(:, n), alone.final_states);
            end
        end

    end

    methods (Access = private)

        function verifySameEstimate(tc, state, covariance, expected, ...
                                    expected_covariance)
            % Rounding in the prior reaches the posterior through the gain, so the
            % scale is each entry's standard deviation. A millionth of it changes
            % no use of the estimate.
            SIGMA_FRACTION = 1e-6;
            sigma = sqrt(diag(expected_covariance));
            tc.verifyLessThanOrEqual(abs(state - expected), SIGMA_FRACTION * sigma);
            tc.verifyLessThanOrEqual(abs(covariance - expected_covariance), ...
                                     SIGMA_FRACTION * (sigma * sigma'));
        end

    end
end

function [inputs, initial, starts, draws] = trialInputs()
    % Three trials of the two-update scenario: their starts and noise draws.
    [config, parameters, scenario, initial] = testInputs.twoUpdateScenario();
    inputs = coa.sim.internal.estimate.passInputs(scenario, config, parameters, 2);
    stream = RandStream("mt19937ar", "Seed", 5);
    count = 3;
    starts = initial.state + initial.factor * randn(stream, 18, count);
    draws = randn(stream, size(inputs.plan.noise, 1), numel(inputs.times), count);
end
