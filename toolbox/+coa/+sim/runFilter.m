% Copyright (c) 2026 Andrew Binder

function filter_run = runFilter(stream, scenario, initial_state, ...
                                initial_covariance, config, parameters, options)
    % RUNFILTER Propagate to each measurement, update, then continue from the posterior.
    % filter_run = coa.sim.runFilter(stream, scenario, initial_state,
    %     initial_covariance, config, parameters, 'samples_per_interval', n)
    % records the prediction history at n evenly spaced times per update
    % interval (default 31), endpoints included. parameters is
    % coa.sim.loadEphemeris output.
    % filter_run has fields history (errors, truth - estimate, and 1-sigma
    % bounds in km and m/s, see
    % coa.sim.internal.report.appendPredictionHistory), updates (per-update
    % results in fixed-scale rotating coordinates), and final_state and
    % final_covariance at the end of the scenario, also rotating.
    % final_covariance includes the tether's curvature term
    % (eq:pf-curvature-split); the predicted sigmas in history do not. The
    % measurement noise comes from stream, a RandStream.
    arguments
        stream (1, 1) RandStream
        scenario (1, 1) struct
        initial_state (18, 1) double
        initial_covariance (18, 18) double
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
        options.samples_per_interval (1, 1) double {mustBeIntegerAtLeastTwo} = 31
    end
    %| pragma Justify(metric, "parameters", "random stream input");
    import coa.sim.internal.report.appendPredictionHistory

    pass = coa.sim.internal.estimate.filterPass(stream, scenario, initial_state, ...
                                                initial_covariance, config, ...
                                                parameters, ...
                                                options.samples_per_interval);
    samples_per_interval = options.samples_per_interval;

    % Prediction history: samples of each propagation segment, then the
    % posterior at its measurement time.
    filter_run.history = coa.sim.internal.report.emptyHistory();
    times = config.measurement_times;
    previous_time = 0;
    for k = 1:numel(times)
        sample_times = linspace(previous_time, times(k), samples_per_interval);

        % After the first segment, skip the start sample: it is the previous
        % posterior, already recorded.
        samples = (1 + (k > 1)):numel(sample_times);
        filter_run.history = appendSegment(filter_run.history, ...
                                           pass.samples(:, samples, k), ...
                                           scenario.truth_solution, ...
                                           sample_times(samples), config, parameters);

        % The posterior at the same time follows, so the plots show the jump.
        update = pass.updates(k);
        posterior = coa.filter.packStateCovariance(update.posterior_state, ...
                                                   update.posterior_covariance);
        filter_run.history = appendPredictionHistory(filter_run.history, times(k), ...
                                                     posterior, update.truth_state, ...
                                                     config, parameters);
        previous_time = times(k);
    end
    filter_run.updates = pass.reported;

    % Prediction only (no update) from the last measurement to the end.
    if previous_time < config.duration
        sample_times = linspace(previous_time, config.duration, samples_per_interval);
        samples = 2:numel(sample_times);
        filter_run.history = appendSegment(filter_run.history, ...
                                           pass.samples(:, samples, end), ...
                                           scenario.truth_solution, ...
                                           sample_times(samples), config, parameters);
    end

    % Report the end-of-scenario estimate in fixed-scale rotating coordinates.
    J = coa.sim.internal.report.reportingJacobian(config.duration, parameters);
    [final_state, final_covariance] = ...
        coa.filter.unpackStateCovariance(pass.final_packed);
    filter_run.final_state = J * final_state;
    filter_run.final_covariance = J * final_covariance * J';
end

function history = appendSegment(history, packed, truth_solution, times, config, ...
                                 parameters)
    % APPENDSEGMENT Append a propagation segment's samples at times to history.
    %   packed is 342xN [x; P(:)] at the 1xN times and truth_solution an ODE
    %   solution evaluated with deval;
    %   see coa.sim.internal.report.appendPredictionHistory.
    import coa.sim.internal.report.appendPredictionHistory
    history = appendPredictionHistory(history, times, packed, ...
                                      deval(truth_solution, times), config, ...
                                      parameters);
end

function mustBeIntegerAtLeastTwo(value)
    % Each interval needs at least its two endpoints.
    mustBeInteger(value);
    mustBeGreaterThanOrEqual(value, 2);
end
