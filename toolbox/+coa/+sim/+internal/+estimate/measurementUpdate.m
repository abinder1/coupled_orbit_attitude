% Copyright (c) 2026 Andrew Binder

function update = measurementUpdate(stream, packed_prior, truth_state, sensing, ...
                                    config, parameters, time)
    % MEASUREMENTUPDATE Simulate one noisy observation and apply the EKF update.
    %   update = coa.sim.internal.estimate.measurementUpdate(stream, ...
    %       packed_prior, truth_state, sensing, config, parameters, time)
    % States are pulsating at the scalar nondimensional time. packed_prior is
    % the 342x1 prior [x; P(:)] from coa.filter.packStateCovariance and
    % truth_state the 18x1 truth. update is the ekfUpdate
    % info struct plus the truth, prior and posterior states, the posterior
    % covariance and the noise Cholesky factor. The noise comes from stream,
    % a RandStream; the global stream is never touched
    % (coa.sim.internal.estimate.simulateObservation). sensing holds what
    % stays fixed over a run: covariances, the sensor noise struct of
    % coa.meas.covariances, and angle_rows, the angular rows of the stacked
    % measurement (coa.meas.groups).
    arguments
        stream (1, 1) RandStream
        packed_prior (342, 1) double
        truth_state (18, 1) double
        sensing (1, 1) struct
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
        time (1, 1) double
    end
    %| pragma Justify(metric, "parameters", "random stream input");
    import coa.sim.internal.report.reportingJacobian
    [prior_state, prior_covariance] = coa.filter.unpackStateCovariance(packed_prior);

    % The sensors see fixed-scale rotating coordinates, through J.
    sensors = config.measurement_sensors;
    J = reportingJacobian(time, parameters);
    adapter = @coa.meas.pulsatingMeasurementModels;
    model = @(state) adapter(state, J, sensors, sensing.covariances);

    [observation, noise_chol] = ...
        coa.sim.internal.estimate.simulateObservation(stream, model, truth_state);

    [posterior_state, posterior_covariance, info] = ...
        coa.filter.ekfUpdate(prior_state, prior_covariance, observation, ...
                             model, "angle_rows", sensing.angle_rows, ...
                             "max_iterations", config.ekf_iterations);

    update = info;
    update.truth_state = truth_state;
    update.prior_state = prior_state;
    update.posterior_state = posterior_state;
    update.posterior_covariance = posterior_covariance;
    update.noise_chol = noise_chol;
end
