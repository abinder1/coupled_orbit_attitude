% Copyright (c) 2026 Andrew Binder

function update = measurementUpdate(stream, packed_prior, truth_state, ...
                                    measurement_covariances, config, ...
                                    parameters, time)
    % MEASUREMENTUPDATE Simulate one noisy observation and apply the EKF update.
    % States are pulsating at nondimensional time. packed_prior is the prior
    % [x; P(:)] from coa.filter.packStateCovariance. update is the ekfUpdate
    % info struct plus the truth, prior and posterior states, the posterior
    % covariance and the noise Cholesky factor. The noise comes from stream,
    % a RandStream; the global stream is never touched.
    %   Implements eq:pf-simulated-measurement (docs/derivations/pulsating_filter.tex).
    arguments
        stream (1, 1) RandStream
        packed_prior (342, 1) double
        truth_state (18, 1) double
        measurement_covariances (1, 1) struct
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
    model = @(state) adapter(state, J, sensors, measurement_covariances);

    % Truth measurement plus noise L * randn, so that cov = L * L' = R.
    [true_measurement, ~, noise_covariance] = model(truth_state);
    noise_chol = chol(noise_covariance, 'lower');
    observation = true_measurement + noise_chol * randn(stream, size(true_measurement));
    [~, angle_rows] = coa.meas.groups(sensors);

    [posterior_state, posterior_covariance, info] = ...
        coa.filter.ekfUpdate(prior_state, prior_covariance, observation, ...
                             model, "angle_rows", angle_rows, ...
                             "max_iterations", config.ekf_iterations);

    update = info;
    update.truth_state = truth_state;
    update.prior_state = prior_state;
    update.posterior_state = posterior_state;
    update.posterior_covariance = posterior_covariance;
    update.noise_chol = noise_chol;
end
