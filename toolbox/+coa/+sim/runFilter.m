% Copyright (c) 2026 Andrew Binder

function filter_run = runFilter(scenario, initial_state, ...
                                initial_covariance, config, options)
    % RUNFILTER Propagate to each measurement, update, then continue from the posterior.
    % filter_run = coa.sim.runFilter(scenario, initial_state, initial_covariance,
    %     config, 'samples_per_interval', n) records the prediction history at n
    % evenly spaced times per update interval (default 31), endpoints included.
    arguments
        scenario
        initial_state
        initial_covariance
        config (1, 1) coa.sim.ScenarioConfig
        options.samples_per_interval (1, 1) double {mustBeIntegerAtLeastTwo} = 31
    end
    import coa.sim.*
    import coa.sim.internal.*
    import coa.filter.packStateCovariance
    import coa.filter.unpackStateCovariance
    filter_rhs = filterDynamicsFunction(config, ...
                                        config.process_noise);
    abs_tolerance = [1e-10 * ones(18, 1); 1e-24 * ones(324, 1)];
    filter_options = odeset('RelTol', 1e-9, 'AbsTol', abs_tolerance);

    length_scale = config.length_scale;
    velocity_scale = length_scale / config.time_scale;
    covariance_fn = @coa.meas.measurementCovariances;
    measurement_covariances = covariance_fn(length_scale, velocity_scale);
    packed_state = packStateCovariance(initial_state, initial_covariance);
    previous_time = 0;
    filter_run.history = emptyHistory();

    for k = 1:numel(config.measurement_times)
        measurement_time = config.measurement_times(k);
        time_span = [previous_time, measurement_time];
        filter_solution = propagateFilter(filter_rhs, time_span, ...
                                          packed_state, filter_options);
        sample_interval = linspace(previous_time, measurement_time, ...
                                   options.samples_per_interval);
        filter_samples = deval(filter_solution, sample_interval);
        truth_samples = deval(scenario.truth_solution, sample_interval);
        first_sample = 1 + (k > 1);
        samples = first_sample:numel(sample_interval);
        filter_run.history = ...
            appendPredictionHistory(filter_run.history, ...
                                    sample_interval(samples), ...
                                    filter_samples(:, samples), ...
                                    truth_samples(:, samples), config);

        [prior_state, prior_covariance] = ...
            unpackStateCovariance(filter_solution.y(:, end));
        truth_state = deval(scenario.truth_solution, measurement_time);
        update = measurementUpdate(prior_state, prior_covariance, ...
                                   truth_state, ...
                                   measurement_covariances, config, ...
                                   measurement_time);

        packed_state = packStateCovariance(update.posterior_state, ...
                                           update.posterior_covariance);
        filter_run.updates(k, 1) = ...
            reportingUpdate(update, measurement_time, config);
        filter_run.history = ...
            appendPredictionHistory(filter_run.history, ...
                                    measurement_time, packed_state, ...
                                    truth_state, config);
        previous_time = measurement_time;
    end

    % Predict (no update) from the last measurement to the end of the scenario.
    final_packed = packed_state;
    if previous_time < config.duration
        filter_solution = propagateFilter(filter_rhs, ...
                                          [previous_time, config.duration], ...
                                          packed_state, filter_options);
        sample_interval = linspace(previous_time, config.duration, ...
                                   options.samples_per_interval);
        filter_samples = deval(filter_solution, sample_interval);
        truth_samples = deval(scenario.truth_solution, sample_interval);
        samples = 2:numel(sample_interval);
        filter_run.history = ...
            appendPredictionHistory(filter_run.history, ...
                                    sample_interval(samples), ...
                                    filter_samples(:, samples), ...
                                    truth_samples(:, samples), config);
        final_packed = filter_solution.y(:, end);
    end
    J = reportingJacobian(config.duration, config);
    [final_state, final_covariance] = unpackStateCovariance(final_packed);
    filter_run.final_state = J * final_state;
    filter_run.final_covariance = J * final_covariance * J';
end

function mustBeIntegerAtLeastTwo(value)
    mustBeInteger(value);
    mustBeGreaterThanOrEqual(value, 2);
end
