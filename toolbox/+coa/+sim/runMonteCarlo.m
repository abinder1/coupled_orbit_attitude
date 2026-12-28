% Copyright (c) 2026 Andrew Binder

function monte_carlo = runMonteCarlo(stream, scenario, initial, filter_run, ...
                                     config, parameters, options)
    % RUNMONTECARLO Run the full EKF repeatedly against the shared truth.
    % Each run draws a fresh initial estimate sample and measurement noise.
    % Every run integrates its own covariance and computes its own gains,
    % so ANEES tests the filter as implemented.
    % monte_carlo = coa.sim.runMonteCarlo(stream, scenario, initial, filter_run,
    %     config, parameters, 'run_count', n, 'nees_confidence', p) runs n
    % trials (default 100) and sets the two-sided ANEES bounds at confidence
    % p (default 0.95). initial holds the state, covariance and factor
    % returned by coa.sim.makeInitialEstimate.
    % filter_run is the coa.sim.runFilter reference run; its updates supply
    % the plotted reference covariances.
    % Measurement noise and initial errors come from stream, a RandStream;
    % the global stream is never touched.
    arguments
        stream (1, 1) RandStream
        scenario (1, 1) struct
        initial (1, 1) struct
        filter_run (1, 1) struct
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
        options.run_count (1, 1) double {mustBeInteger, mustBePositive} = 100
        options.nees_confidence (1, 1) double {mustBeProbability} = 0.95
    end
    %| pragma Justify(metric, "parameters", "random stream input");
    import coa.sim.internal.report.makeEndpoint

    blocks = coa.sim.internal.report.neesBlocks();
    updates = filter_run.updates;
    run_count = options.run_count;
    trials = runTrials(stream, scenario, initial, config, parameters, run_count);
    errors = trials.errors;

    % Every analysis derives from these stored arrays and reference-run
    % covariances, so new metrics and plots never need further propagation.
    monte_carlo.errors = errors;                  % [run, update, state]: truth - est.
    monte_carlo.innovations = trials.innovations; % [run, update, measurement row]
    monte_carlo.residuals = trials.residuals;     % post-fit, same shape
    monte_carlo.converged = trials.converged;     % [run, update]: iterated EKF
    monte_carlo.reference_updates = updates;      % reference run shown in plots
    monte_carlo.covariances = cat(3, updates.posterior_covariance);
    monte_carlo.blocks = blocks;
    monte_carlo.nees = coa.filter.computeNees(errors, trials.covariances, blocks);
    % [update, block]; squeeze would turn a single update's row into a column.
    monte_carlo.anees = reshape(mean(monte_carlo.nees, 1), [], numel(blocks));

    % time_scale is seconds per solver time unit.
    to_minutes = config.time_scale / coa.util.secondsPerMinute();
    monte_carlo.time_minutes = config.measurement_times * to_minutes;
    monte_carlo.run_count = run_count;

    % Final-time snapshots: the last measurement update, then the
    % prediction-only end of the scenario. Corner-type analyses loop over these.
    update_endpoint = ...
        makeEndpoint('final update', ...
                     config.measurement_times(end) * to_minutes, ...
                     reshape(errors(:, end, :), run_count, []), ...
                     monte_carlo.covariances(:, :, end), ...
                     updates(end).posterior_state);
    predicted_endpoint = ...
        makeEndpoint('prediction only', ...
                     config.duration * to_minutes, trials.final_errors, ...
                     filter_run.final_covariance, ...
                     filter_run.final_state);
    monte_carlo.endpoints = [update_endpoint, predicted_endpoint];

    % ANEES acceptance bounds per block: the mean of run_count chi-square(dof).
    [monte_carlo.bounds.lower, monte_carlo.bounds.upper] = ...
        coa.filter.meanChiSquareBounds(run_count, [blocks.dof], ...
                                       options.nees_confidence);
end

function trials = runTrials(stream, scenario, initial, config, parameters, run_count)
    % RUNTRIALS Run the filter run_count times from fresh initial samples.
    %   Initial errors and measurement noise come from stream.
    %   trials holds errors [run, update, state] (truth - estimate),
    %   innovations and residuals [run, update, measurement row], converged
    %   [run, update] (coa.filter.ekfUpdate's flag),
    %   covariances [state, state, update, run] and final_errors
    %   [run, state], the prediction-only error at the end in fixed-scale
    %   rotating units. Progress is printed at each further 10% of the runs.
    step_count = numel(config.measurement_times);
    state_length = coa.util.stateLength();
    inputs = coa.sim.internal.estimate.passInputs(scenario, config, parameters, 2);
    measurement_count = size(inputs.plan.noise, 1);
    trials.errors = zeros(run_count, step_count, state_length);
    trials.innovations = zeros(run_count, step_count, measurement_count);
    trials.residuals = zeros(size(trials.innovations));
    trials.covariances = zeros(state_length, state_length, step_count, run_count);
    trials.converged = false(run_count, step_count);
    trials.final_errors = zeros(run_count, state_length);

    % Every run starts from its own sample but shares the truth trajectory,
    % so the map of the final error to fixed-scale rotating units is shared.
    final_jacobian = coa.sim.internal.report.reportingJacobian(config.duration, ...
                                                               parameters);
    final_truth = scenario.truth_solution.y(:, end);

    % Ten blocks, so progress can be printed at each further 10% of the runs.
    timer = tic;
    bounds = unique(round(linspace(0, run_count, 11)));
    for block = 1:numel(bounds) - 1
        runs = bounds(block) + 1:bounds(block + 1);

        % Drawn run by run, so a run's numbers do not depend on the blocks.
        starts = zeros(state_length, numel(runs));
        draws = zeros(measurement_count, step_count, numel(runs));
        for n = 1:numel(runs)
            starts(:, n) = coa.sim.perturbInitialState(stream, initial.state, ...
                                                       initial.factor);
            draws(:, :, n) = randn(stream, measurement_count, step_count);
        end
        results = coa.compiled.call("filterTrials", inputs, starts, ...
                                    initial.covariance, draws);
        trials.errors(runs, :, :) = permute(results.errors, [3, 2, 1]);
        trials.innovations(runs, :, :) = permute(results.innovations, [3, 2, 1]);
        trials.residuals(runs, :, :) = permute(results.residuals, [3, 2, 1]);
        trials.converged(runs, :) = results.converged';
        trials.covariances(:, :, :, runs) = results.covariances;

        % Prediction-only error at the end, in fixed-scale rotating units.
        trials.final_errors(runs, :) = ...
            (final_jacobian * (final_truth - results.final_states))';

        % Report progress, and the time left at the pace so far.
        trial = runs(end);
        elapsed = toc(timer);
        fprintf(['  Monte Carlo: %d/%d runs (%3.0f%%), %.0f s elapsed, ' ...
                 '~%.0f s remaining\n'], trial, run_count, ...
                100 * trial / run_count, elapsed, ...
                elapsed * (run_count - trial) / trial);
    end
end

function mustBeProbability(value)
    % Confidence strictly between 0 and 1.
    mustBeInRange(value, 0, 1, 'exclusive');
end
