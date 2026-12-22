% Copyright (c) 2026 Andrew Binder

function [config, parameters, scenario, initial] = twoUpdateScenario()
    % TWOUPDATESCENARIO Short synthetic scenario with two noniterated EKF updates.
    % scenario is its truth (coa.sim.propagateScenario) and initial the struct
    % coa.sim.runMonteCarlo takes.
    [parameters, config] = testInputs.syntheticScenarioInputs();
    config.measurement_sensors = ["dsn_range_rate", "gnss_position"];
    config.ekf_iterations = 1;
    config.measurement_times = [0.001, 0.002];
    [state, covariance, factor] = coa.sim.makeInitialEstimate(config, parameters);
    initial = struct('state', state, 'covariance', covariance, 'factor', factor);
    scenario = coa.sim.propagateScenario(state, config, parameters);
end
