% Copyright (c) 2026 Andrew Binder

function monte_carlo = runMonteCarlo(scenario, initial_state, ...
                                     initial_covariance, ...
                                     initial_factor, filter_run, config, ...
                                     options)
    % RUNMONTECARLO Run the full EKF repeatedly against the shared truth.
    % Repeat the full EKF against the fixed truth, with a fresh initial estimate
    % sample and measurement noise per run. Every run integrates its
    % own covariance and computes its own gains, so ANEES tests the
    % filter as implemented.
    % monte_carlo = coa.sim.runMonteCarlo(scenario, initial_state,
    %     initial_covariance, initial_factor, filter_run, config,
    %     'run_count', n, 'nees_confidence', p) runs n trials (default 100) and
    % sets the two-sided ANEES bounds at confidence p (default 0.95).
    arguments
        scenario
        initial_state
        initial_covariance
        initial_factor
        filter_run
        config (1, 1) coa.sim.ScenarioConfig
        options.run_count (1, 1) double {mustBeInteger, mustBePositive} = 100
        options.nees_confidence (1, 1) double {mustBeProbability} = 0.95
    end
    import coa.sim.*
    import coa.sim.internal.*
    import coa.filter.packStateCovariance
    import coa.filter.unpackStateCovariance
    filter_rhs = filterDynamicsFunction(config, ...
                                        config.process_noise);
    abs_tolerance = [1e-10 * ones(18, 1); 1e-24 * ones(324, 1)];
    filter_options = odeset('RelTol', 1e-9, 'AbsTol', abs_tolerance);
    velocity_scale = config.length_scale / config.time_scale;
    measurement_covariances = ...
        coa.meas.measurementCovariances(config.length_scale, velocity_scale);

    blocks = coa.sim.internal.neesBlocks();
    updates = filter_run.updates;
    run_count = options.run_count;
    step_count = numel(config.measurement_times);
    errors = zeros(run_count, step_count, 18);
    measurement_count = numel(updates(1).innovation);
    innovations = zeros(run_count, step_count, measurement_count);
    residuals = zeros(size(innovations));
    run_covariances = zeros(18, 18, step_count, run_count);
    final_errors = zeros(run_count, 18);

    timer = tic;
    for run = 1:run_count
        truth_solution = scenario.truth_solution;
        sampled_state = perturbInitialState(initial_state, ...
                                            initial_factor);
        packed_state = packStateCovariance(sampled_state, initial_covariance);
        previous_time = 0;

        for k = 1:step_count
            time = config.measurement_times(k);
            solution = propagateFilter(filter_rhs, [previous_time, time], ...
                                       packed_state, filter_options);
            truth_state = deval(truth_solution, time);
            [prior, prior_covariance] = unpackStateCovariance(solution.y(:, end));
            update_fn = @measurementUpdate;
            update = update_fn(prior, prior_covariance, truth_state, ...
                               measurement_covariances, config, time);
            packed_state = packStateCovariance(update.posterior_state, ...
                                               update.posterior_covariance);
            previous_time = time;

            reported = reportingUpdate(update, time, config);
            errors(run, k, :) = reported.truth_state - reported.posterior_state;
            innovations(run, k, :) = update.innovation;
            residuals(run, k, :) = update.residual;
            run_covariances(:, :, k, run) = reported.posterior_covariance;
        end

        % Coast (no update) to the end of the scenario.
        time_span = [previous_time, config.duration];
        solution = propagateFilter(filter_rhs, time_span, packed_state, ...
                                   filter_options);
        J = reportingJacobian(config.duration, config);
        final_errors(run, :) = J * (truth_solution.y(:, end) - ...
                                    solution.y(1:18, end));

        if run == run_count || floor(10 * run / run_count) > ...
                floor(10 * (run - 1) / run_count)
            elapsed = toc(timer);
            fprintf(['  Monte Carlo: %d/%d runs (%3.0f%%), %.0f s elapsed, ' ...
                     '~%.0f s remaining\n'], run, run_count, ...
                    100 * run / run_count, elapsed, ...
                    elapsed * (run_count - run) / run);
        end
    end

    % Every analysis derives from these stored arrays and reference-run
    % covariances, so new metrics and plots never need further propagation.
    monte_carlo.errors = errors;           % [run, update, state]: truth - est.
    monte_carlo.innovations = innovations; % [run, update, measurement row]
    monte_carlo.residuals = residuals;            % post-fit, same shape
    monte_carlo.reference_updates = updates;      % reference run shown in plots
    monte_carlo.covariances = cat(3, updates.posterior_covariance);
    monte_carlo.blocks = blocks;
    monte_carlo.nees = coa.filter.computeNees(errors, run_covariances, blocks);
    monte_carlo.anees = squeeze(mean(monte_carlo.nees, 1));
    monte_carlo.time_minutes = ...
        config.measurement_times * config.time_scale / 60;
    monte_carlo.run_count = run_count;
    % Final-time snapshots: the last measurement update, then the
    % prediction-only end of the scenario. Corner-type analyses loop over these.
    to_minutes = config.time_scale / 60;
    update_endpoint = ...
        coa.sim.internal.makeEndpoint('final update', ...
                                      config.measurement_times(end) * to_minutes, ...
                                      squeeze(errors(:, end, :)), ...
                                      monte_carlo.covariances(:, :, end), ...
                                      updates(end).posterior_state);
    predicted_endpoint = ...
        coa.sim.internal.makeEndpoint('prediction only', ...
                                      config.duration * to_minutes, final_errors, ...
                                      filter_run.final_covariance, ...
                                      filter_run.final_state);
    monte_carlo.endpoints = [update_endpoint, predicted_endpoint];
    [monte_carlo.bounds.lower, monte_carlo.bounds.upper] = ...
        coa.filter.meanChiSquareBounds(run_count, [blocks.dof], ...
                                       options.nees_confidence);
end

function mustBeProbability(value)
    mustBeInRange(value, 0, 1, 'exclusive');
end
