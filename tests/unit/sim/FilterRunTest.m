% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        FilterRunTest < matlab.unittest.TestCase
    % Tests for the coa.sim filter, measurement update, reporting and Monte Carlo
    % (eq:pf-simulated-measurement, eq:pf-reporting-map, eq:pf-dimensional-reporting)
    properties (Constant)
        % Any noise draw must pass; the seeds are fixed only so a failure repeats.
        update_seed = 12
        run_seed = 11
    end

    methods (Test)

        function pulsatingEstimateAndFilterUseScaledFrame(tc)
            % The initial estimate must map to the rotating one through the three-body
            % Jacobian J, and the filter RHS must give the payload the pulsating CR3BP.
            import coa.sim.makeInitialEstimate
            import coa.sim.internal.estimate.calibratedProcessNoise
            import coa.sim.internal.estimate.filterRhs
            import coa.sim.internal.initial.initialCovariance

            % The pulsating covariance maps back to the rotating one through J,
            % with position-velocity cross terms from the separation rate.
            [parameters, config] = testInputs.syntheticScenarioInputs();
            [state, covariance, factor] = makeInitialEstimate(config, parameters);
            [rotating_covariance, rotating_factor] = initialCovariance(config);
            frame = coa.frame.scales(0, parameters);
            jacobian = @coa.frame.pulsatingThreeBodyJacobian;
            J = jacobian(frame.separation, frame.separation_rate);

            % Variances here are about 1e-7 in nondimensional units, so the
            % tolerance scales with each matrix's norm: 100 eps covers the
            % rounding of a few 18x18 products.
            rounding = 100 * eps;
            tc.verifyEqual(J * covariance * J', rotating_covariance, ...
                           'AbsTol', rounding * norm(rotating_covariance));
            tc.verifyEqual(J * factor, rotating_factor, ...
                           'AbsTol', rounding * norm(rotating_factor));
            tc.verifyEqual(covariance, factor * factor', ...
                           'AbsTol', rounding * norm(covariance));
            tc.verifyGreaterThan(norm(covariance(1:9, 10:18), 'fro'), 1e-15);

            % The payload rows of the filter RHS are the pulsating CR3BP.
            noise = calibratedProcessNoise(config);
            time = config.duration / 2;
            derivative = filterRhs(time, [state; covariance(:)], config, ...
                                   parameters, noise);
            frame = coa.frame.scales(time, parameters);
            mu = coa.orbit.massRatioFromGm(parameters.force);
            payload = state([7:9, 16:18]);
            expected = coa.orbit.pulsatingCr3bp(payload, mu, frame.rate, ...
                                                frame.rate_dot);
            tc.verifyEqual(derivative(16:18), expected, 'AbsTol', 1e-12);
            tc.verifyTrue(all(isfinite(derivative)));
        end

        function pulsatingMeasurementUpdateAndStatisticsAreFrameInvariant(tc)
            % A pulsating-coordinate update mapped back must equal an EKF update done in
            % rotating coordinates with the same noise draw (fixedFrameUpdate), and NEES
            % must not depend on the frame.
            import coa.sim.internal.estimate.measurementUpdate
            import coa.sim.internal.report.reportingJacobian
            import coa.sim.internal.report.reportingUpdate

            % A rotating prior and covariance, expressed in pulsating terms.
            [parameters, config, rotating_truth] = ...
                testInputs.syntheticEphemerisInputs();
            config.ekf_iterations = 1;
            time = 0.12;
            J = reportingJacobian(time, parameters);
            rotating_prior = rotating_truth + (1:18)' * 1e-5;
            A = eye(18) + 0.01 * reshape(sin(1:324), 18, 18);
            rotating_P = 1e-5 * (A * A');
            covariances = coa.meas.covariances(1, 1);

            % Replaying one stream gives both updates the same measurement noise.
            stream = RandStream("mt19937ar", "Seed", tc.update_seed);
            prior = coa.filter.packStateCovariance(J \ rotating_prior, ...
                                                   (J \ rotating_P) / J');
            [~, angle_rows] = coa.meas.groups(config.measurement_sensors);
            sensing = struct('covariances', covariances, 'angle_rows', angle_rows);
            update = measurementUpdate(stream, prior, J \ rotating_truth, ...
                                       sensing, config, parameters, time);
            reset(stream);
            fixed = fixedFrameUpdate(stream, rotating_prior, rotating_P, ...
                                     rotating_truth, covariances, config);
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
            % Reported errors and sigmas must be J times the error (truth - estimate)
            % and J P J' with the full time-dependent J, in km and m/s; a wrong sample
            % count is an error.
            import coa.sim.reportingStates
            import coa.sim.internal.report.appendPredictionHistory
            import coa.sim.internal.report.emptyHistory
            import coa.sim.internal.report.reportingJacobian

            % A fully correlated covariance, so dropping cross terms would show.
            [parameters, config, state] = testInputs.syntheticEphemerisInputs();
            times = [0, 0.12];
            A = eye(18) + reshape(sin(1:324), 18, 18) / 10;
            P = A * A';
            state_error = (1:18)' / 100;
            packed = repmat([state - state_error; P(:)], 1, 2);
            truth = repmat(state, 1, 2);
            history = appendPredictionHistory(emptyHistory(), times, ...
                                              packed, truth, config, parameters);
            rotating = reportingStates(times, truth, parameters);

            for k = 1:2
                J = reportingJacobian(times(k), parameters);
                rot_error = J * state_error;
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
            % A two-run Monte Carlo with two updates must give finite NEES of the right
            % size, no NIS fields, and update truths equal to J times the propagation;
            % a one-run Monte Carlo must keep [runs x 18] endpoint errors.
            import coa.sim.runFilter
            import coa.sim.runMonteCarlo
            import coa.sim.internal.report.reportingJacobian

            [config, parameters, scenario, initial] = twoUpdateScenario();

            % All the noise comes from this stream; the global one stays as it was.
            stream = RandStream("mt19937ar", "Seed", tc.run_seed);
            global_before = rng;
            filter_run = runFilter(stream, scenario, initial.state, ...
                                   initial.covariance, config, parameters, ...
                                   'samples_per_interval', 3);
            result = runMonteCarlo(stream, scenario, initial, filter_run, config, ...
                                   parameters, 'run_count', 2);
            tc.verifyEqual(rng, global_before);
            tc.verifySize(result.errors, [2, 2, 18]);
            tc.verifyTrue(all(isfinite(result.nees), 'all'));
            tc.verifyFalse(isfield(result, 'nis'));
            tc.verifyFalse(isfield(result, 'anis'));
            tc.verifySize(result.endpoints(1).errors, [2, 18]);

            % One run keeps the [runs x 18] endpoint shape the plots multiply by.
            one_run = runMonteCarlo(stream, scenario, initial, filter_run, config, ...
                                    parameters, 'run_count', 1);
            tc.verifySize(one_run.endpoints(1).errors, [1, 18]);
            tc.verifySize(one_run.endpoints(2).errors, [1, 18]);

            for k = 1:numel(config.measurement_times)
                time = config.measurement_times(k);
                J = reportingJacobian(time, parameters);
                expected_truth = J * deval(scenario.truth_solution, time);

                tc.verifyEqual(filter_run.updates(k).truth_state, expected_truth, ...
                               'AbsTol', 1e-12);
            end
        end

        function errorsAreTruthMinusEstimate(tc)
            % The Monte Carlo errors and the prediction history must both be truth
            % minus estimate, so NEES and RMSE (blind to the sign) cannot hide a flip.
            % Replaying a one-run Monte Carlo's stream by hand gives its estimates.
            import coa.sim.perturbInitialState
            import coa.sim.runFilter
            import coa.sim.runMonteCarlo
            import coa.sim.internal.report.reportingJacobian

            [config, parameters, scenario, initial] = twoUpdateScenario();
            stream = RandStream("mt19937ar", "Seed", tc.run_seed);
            sampled = perturbInitialState(stream, initial.state, initial.factor);
            replay = runFilter(stream, scenario, sampled, initial.covariance, ...
                               config, parameters, 'samples_per_interval', 3);
            reset(stream);
            result = runMonteCarlo(stream, scenario, initial, replay, config, ...
                                   parameters, 'run_count', 1);

            % At each update, then at the end of the scenario.
            for k = 1:numel(replay.updates)
                update = replay.updates(k);
                tc.verifyEqual(squeeze(result.errors(1, k, :)), ...
                               update.truth_state - update.posterior_state);
            end
            J = reportingJacobian(config.duration, parameters);
            final_truth = J * scenario.truth_solution.y(:, end);
            final_error = result.endpoints(2).errors';

            % Mapping before or after subtracting two order-one states leaves
            % a few eps of rounding.
            rounding = 100 * eps;
            tc.verifyEqual(final_error, final_truth - replay.final_state, ...
                           'AbsTol', rounding);

            % The history's last column is the same error in km and m/s.
            position_error = final_error(coa.util.positionRows()) * ...
                             config.length_scale;
            tc.verifyEqual(replay.history.position_error(:, end), position_error, ...
                           'AbsTol', rounding * config.length_scale);
            speed_scale = config.length_scale / config.time_scale * ...
                          coa.util.metersPerKilometer();
            velocity_error = final_error(coa.util.velocityRows()) * speed_scale;
            tc.verifyEqual(replay.history.velocity_error(:, end), velocity_error, ...
                           'AbsTol', rounding * speed_scale);
            tc.verifyGreaterThan(norm(position_error), 0);
        end

    end
end

function [config, parameters, scenario, initial] = twoUpdateScenario()
    % A short synthetic scenario with two updates of a noniterated EKF, its
    % truth, and the initial struct coa.sim.runMonteCarlo takes.
    [parameters, config] = testInputs.syntheticScenarioInputs();
    config.measurement_sensors = ["dsn_range_rate", "gnss_position"];
    config.ekf_iterations = 1;
    config.measurement_times = [0.001, 0.002];
    [state, covariance, factor] = coa.sim.makeInitialEstimate(config, parameters);
    initial = struct('state', state, 'covariance', covariance, 'factor', factor);
    scenario = coa.sim.propagateScenario(state, config, parameters);
end

function update = fixedFrameUpdate(stream, prior_state, prior_covariance, ...
                                   truth_state, covariances, config)
    % measurementUpdate with the sensors applied directly to fixed-scale
    % rotating states, a reference for the pulsating-coordinate update. The
    % noise is drawn from stream.
    sensors = config.measurement_sensors;
    model = @(state) coa.meas.models(state, sensors, covariances);
    [true_measurement, ~, noise_covariance] = model(truth_state);
    noise_chol = chol(noise_covariance, 'lower');
    observation = true_measurement + noise_chol * randn(stream, size(true_measurement));
    [~, angle_rows] = coa.meas.groups(sensors);
    [posterior_state, posterior_covariance, update] = ...
        coa.filter.ekfUpdate(prior_state, prior_covariance, observation, model, ...
                             "angle_rows", angle_rows, ...
                             "max_iterations", config.ekf_iterations);
    update.posterior_state = posterior_state;
    update.posterior_covariance = posterior_covariance;
end
