% Copyright (c) 2026 Andrew Binder

classdef FilterRunTest < matlab.unittest.TestCase
    % Tests for the coa.sim filter, measurement update, reporting and Monte Carlo
    % (eq:pf-simulated-measurement, eq:pf-reporting-map, eq:pf-dimensional-reporting)
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            addpath(fullfile(root, 'tests', 'support'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function pulsatingEstimateAndFilterUseScaledFrame(tc)
            % Check that pulsating estimate and filter use scaled frame.
            import coa.sim.makeInitialEstimate
            import coa.sim.internal.estimate.calibratedProcessNoise
            import coa.sim.internal.estimate.filterDynamicsFunction
            import coa.sim.internal.initial.initialCovariance

            % The pulsating covariance maps back to the rotating one through J,
            % with position-velocity cross terms from the separation rate.
            [parameters, config] = syntheticScenarioInputs();
            [state, covariance, factor] = makeInitialEstimate(config, parameters);
            [rotating_covariance, rotating_factor] = initialCovariance(config);
            frame = coa.frame.scales(0, parameters);
            jacobian = @coa.frame.pulsatingThreeBodyJacobian;
            J = jacobian(frame.separation, frame.separation_rate);

            tc.verifyEqual(J * covariance * J', rotating_covariance, 'AbsTol', 1e-14);
            tc.verifyEqual(J * factor, rotating_factor, 'AbsTol', 1e-14);
            tc.verifyEqual(covariance, factor * factor', 'AbsTol', 1e-14);
            tc.verifyGreaterThan(norm(covariance(1:9, 10:18), 'fro'), 1e-15);

            % The payload rows of the filter RHS are the pulsating CR3BP.
            noise = calibratedProcessNoise(config);
            rhs = filterDynamicsFunction(config, parameters, noise);
            time = config.duration / 2;
            derivative = rhs(time, [state; covariance(:)]);
            frame = coa.frame.scales(time, parameters);
            force = parameters.force;
            mu = force.moon_gm / (force.earth_gm + force.moon_gm);
            payload = state([7:9, 16:18]);
            expected = coa.orbit.pulsatingCr3bp(payload, mu, frame.rate, ...
                                                frame.rate_dot);
            tc.verifyEqual(derivative(16:18), expected, 'AbsTol', 1e-12);
            tc.verifyTrue(all(isfinite(derivative)));
        end

        function pulsatingMeasurementUpdateAndStatisticsAreFrameInvariant(tc)
            % Check that pulsating measurement update and statistics are frame
            % invariant.
            import coa.sim.internal.estimate.measurementUpdate
            import coa.sim.internal.report.reportingJacobian
            import coa.sim.internal.report.reportingUpdate

            % A rotating prior and covariance, expressed in pulsating terms.
            [parameters, config, rotating_truth] = syntheticEphemerisInputs();
            config.ekf_iterations = 1;
            time = 0.12;
            J = reportingJacobian(time, parameters);
            rotating_prior = rotating_truth + (1:18)' * 1e-5;
            A = eye(18) + 0.01 * reshape(sin(1:324), 18, 18);
            rotating_P = 1e-5 * (A * A');
            covariances = coa.meas.covariances(1, 1);

            % The same seed gives both updates the same measurement noise.
            initial_rng = rng;
            tc.addTeardown(@rng, initial_rng);
            rng(12);
            prior = coa.filter.packStateCovariance(J \ rotating_prior, ...
                                                   (J \ rotating_P) / J');
            update = measurementUpdate(prior, J \ rotating_truth, ...
                                       covariances, config, parameters, time);
            rng(12);
            fixed = fixedFrameUpdate(rotating_prior, rotating_P, rotating_truth, ...
                                     covariances, config);
            reported = reportingUpdate(update, time, parameters);

            tc.verifyEqual(reported.posterior_state, fixed.posterior_state, ...
                           'AbsTol', 1e-9);
            tc.verifyEqual(reported.posterior_covariance, ...
                           fixed.posterior_covariance, ...
                           'AbsTol', 1e-11);
            tc.verifyEqual(reported.gain, fixed.gain, 'AbsTol', 1e-8);
            tc.verifyEqual(update.innovation, fixed.innovation, 'AbsTol', 1e-12);
            tc.verifyEqual(update.innovation_covariance, ...
                           fixed.innovation_covariance, ...
                           'AbsTol', 1e-12);

            % NEES is invariant under the linear map, for the whole state and
            % for each body.
            puls_error = update.truth_state - update.posterior_state;
            rot_error = reported.truth_state - reported.posterior_state;
            puls_nees = puls_error' * (update.posterior_covariance \ puls_error);
            rot_nees = rot_error' * (reported.posterior_covariance \ rot_error);

            tc.verifyEqual(puls_nees, rot_nees, 'RelTol', 1e-7);

            for body = 1:3
                rows = coa.util.bodyRows(body);
                a = puls_error(rows)' * ...
                    (update.posterior_covariance(rows, rows) \ puls_error(rows));
                b = rot_error(rows)' * ...
                    (reported.posterior_covariance(rows, rows) \ rot_error(rows));
                tc.verifyEqual(a, b, 'RelTol', 1e-7);
            end
        end

        function reportingUsesCompleteTimeDependentCovariance(tc)
            % Check that reporting uses complete time dependent covariance.
            import coa.sim.reportingStates
            import coa.sim.internal.report.appendPredictionHistory
            import coa.sim.internal.report.emptyHistory
            import coa.sim.internal.report.reportingJacobian

            % A fully correlated covariance, so dropping cross terms would show.
            [parameters, config, state] = syntheticEphemerisInputs();
            config.length_scale = 384400;
            config.time_scale = 375190.258892627;
            times = [0, 0.12];
            A = eye(18) + reshape(sin(1:324), 18, 18) / 10;
            P = A * A';
            error = (1:18)' / 100;
            packed = repmat([state + error; P(:)], 1, 2);
            truth = repmat(state, 1, 2);
            history = appendPredictionHistory(emptyHistory(), times, ...
                                              packed, truth, config, parameters);
            rotating = reportingStates(times, truth, parameters);

            for k = 1:2
                J = reportingJacobian(times(k), parameters);
                rot_error = J * error;
                rot_P = J * P * J';

                tc.verifyEqual(rotating(:, k), J * state, 'AbsTol', 1e-14);
                tc.verifyEqual(history.position_error(:, k), ...
                               rot_error(1:9) * config.length_scale, 'AbsTol', 1e-8);
                scale = config.length_scale / config.time_scale * 1000;

                tc.verifyEqual(history.velocity_error(:, k), ...
                               rot_error(10:18) * scale, 'AbsTol', 1e-10);
                tc.verifyEqual(history.velocity_sigma(:, k), ...
                               sqrt(diag(rot_P(10:18, 10:18))) * scale, ...
                               'AbsTol', 1e-10);

                % Scaling only the velocity block would differ from J P J'.
                simple_P = (J(10, 10)^2) * P(10:18, 10:18);

                tc.verifyGreaterThan(norm(rot_P(10:18, 10:18) - simple_P, 'fro'), ...
                                     1e-8);
            end

            invalid = @() reportingStates(times, truth(:, 1), parameters);

            tc.verifyError(invalid, 'coa:sim:reportingStates:SampleCount');
        end

    end

    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function pulsatingFilterAndMonteCarloRunEndToEnd(tc)
            % Check that pulsating filter and Monte Carlo run end to end.
            import coa.sim.makeInitialEstimate
            import coa.sim.propagateScenario
            import coa.sim.runFilter
            import coa.sim.runMonteCarlo
            import coa.sim.internal.report.reportingJacobian

            [parameters, config] = syntheticScenarioInputs();
            config.measurement_sensors = ["dsn_range_rate", "gnss_position"];
            config.ekf_iterations = 1;
            config.measurement_times = [0.001, 0.002];
            initial_rng = rng;
            tc.addTeardown(@rng, initial_rng);
            rng(11);
            [state, covariance, factor] = makeInitialEstimate(config, parameters);
            scenario = propagateScenario(state, config, parameters);
            run = runFilter(scenario, state, covariance, config, parameters, ...
                            'samples_per_interval', 3);
            initial = struct('state', state, 'covariance', covariance, ...
                             'factor', factor);
            result = runMonteCarlo(scenario, initial, run, config, parameters, ...
                                   'run_count', 2);
            tc.verifySize(result.errors, [2, 2, 18]);
            tc.verifyTrue(all(isfinite(result.nees), 'all'));
            tc.verifyFalse(isfield(result, 'nis'));
            tc.verifyFalse(isfield(result, 'anis'));

            for k = 1:numel(config.measurement_times)
                time = config.measurement_times(k);
                J = reportingJacobian(time, parameters);
                expected_truth = J * deval(scenario.truth_solution, time);

                tc.verifyEqual(run.updates(k).truth_state, expected_truth, ...
                               'AbsTol', 1e-12);
            end
        end

    end
end

function update = fixedFrameUpdate(prior_state, prior_covariance, truth_state, ...
                                   covariances, config)
    % measurementUpdate with the sensors applied directly to fixed-scale
    % rotating states, as the former fixed-frame demo option did.
    sensors = config.measurement_sensors;
    model = @(state) coa.meas.models(state, sensors, covariances);
    [true_measurement, ~, noise_covariance] = model(truth_state);
    noise_chol = chol(noise_covariance, 'lower');
    observation = true_measurement + noise_chol * randn(size(true_measurement));
    [~, angle_rows] = coa.meas.groups(sensors);
    [posterior_state, posterior_covariance, update] = ...
        coa.filter.ekfUpdate(prior_state, prior_covariance, observation, model, ...
                             "angle_rows", angle_rows, ...
                             "max_iterations", config.ekf_iterations);
    update.posterior_state = posterior_state;
    update.posterior_covariance = posterior_covariance;
end
