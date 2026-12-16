% Copyright (c) 2026 Andrew Binder

function update = measurementUpdate(prior_state, prior_covariance, ...
                                    truth_state, ...
                                    measurement_covariances, config, ...
                                    ephemeris, time)
    % MEASUREMENTUPDATE Simulate one noisy observation and apply the EKF update.
    % States are pulsating at nondimensional time. update is the ekfUpdate
    % info struct plus the truth, prior and posterior states, the posterior
    % covariance and the noise Cholesky factor.
    %   Implements eq:pf-simulated-measurement (docs/derivations/pulsating_filter.tex).
    arguments
        prior_state (18, 1) double
        prior_covariance (18, 18) double
        truth_state (18, 1) double
        measurement_covariances (1, 1) struct
        config (1, 1) coa.sim.ScenarioConfig
        ephemeris (1, 1) struct
        time (1, 1) double
    end
    import coa.sim.internal.report.reportingJacobian

    % The sensors see fixed-scale rotating coordinates, through J.
    sensors = config.measurement_sensors;
    J = reportingJacobian(time, ephemeris);
    adapter = @coa.meas.pulsatingMeasurementModels;
    model = @(state) adapter(state, J, sensors, measurement_covariances);

    % Truth measurement plus noise L * randn, so that cov = L * L' = R.
    [true_measurement, ~, noise_covariance] = model(truth_state);
    noise_chol = chol(noise_covariance, 'lower');
    observation = true_measurement + noise_chol * randn(size(true_measurement));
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
