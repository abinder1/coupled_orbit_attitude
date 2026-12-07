% Copyright (c) 2026 Andrew Binder

function monte_carlo = runMonteCarlo(scenario, initial_state, ...
                                     initial_covariance, ...
                                     initial_factor, filter_run, config, ephemeris, ...
                                     options)
    % RUNMONTECARLO Run the full EKF repeatedly against the shared truth.
    % Repeat the full EKF against the fixed truth, with a fresh initial estimate
    % sample and measurement noise per run. Every run integrates its
    % own covariance and computes its own gains, so ANEES tests the
    % filter as implemented.
    % monte_carlo = coa.sim.runMonteCarlo(scenario, initial_state,
    %     initial_covariance, initial_factor, filter_run, config, ephemeris,
    %     'run_count', n, 'nees_confidence', p) runs n trials (default 100) and
    % sets the two-sided ANEES bounds at confidence p (default 0.95).
    % filter_run is the coa.sim.runFilter reference run; its updates fix the
    % measurement size and supply the plotted reference covariances.
    % Measurement noise and initial errors use the global random stream.
    arguments
        scenario (1, 1) struct
        initial_state (18, 1) double
        initial_covariance (18, 18) double
        initial_factor (18, 18) double
        filter_run (1, 1) struct
        config (1, 1) coa.sim.ScenarioConfig
        ephemeris (1, 1) struct
        options.run_count (1, 1) double {mustBeInteger, mustBePositive} = 100
        options.nees_confidence (1, 1) double {mustBeProbability} = 0.95
    end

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

    % Every run starts from its own sample but shares the truth trajectory.
    timer = tic;
    for run = 1:run_count
        sampled_state = coa.sim.perturbInitialState(initial_state, initial_factor);
        pass = coa.sim.internal.filterPass(scenario, sampled_state, ...
                                           initial_covariance, config, ephemeris);
        for k = 1:step_count
            reported = pass.reported(k);
            errors(run, k, :) = reported.truth_state - reported.posterior_state;
            innovations(run, k, :) = pass.updates(k).innovation;
            residuals(run, k, :) = pass.updates(k).residual;
            run_covariances(:, :, k, run) = reported.posterior_covariance;
        end

        % Prediction-only error at the end, in fixed-scale rotating units.
        J = coa.sim.internal.reportingJacobian(config.duration, ephemeris);
        final_errors(run, :) = J * (scenario.truth_solution.y(:, end) - ...
                                    pass.final_packed(1:18));

        % Report progress at each further 10% of the runs.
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

    % ANEES acceptance bounds per block: the mean of run_count chi-square(dof).
    [monte_carlo.bounds.lower, monte_carlo.bounds.upper] = ...
        coa.filter.meanChiSquareBounds(run_count, [blocks.dof], ...
                                       options.nees_confidence);
end

function mustBeProbability(value)
    % Confidence strictly between 0 and 1.
    mustBeInRange(value, 0, 1, 'exclusive');
end
