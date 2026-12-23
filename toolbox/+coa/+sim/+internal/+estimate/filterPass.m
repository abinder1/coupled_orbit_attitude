% Copyright (c) 2026 Andrew Binder

function pass = filterPass(stream, scenario, initial_state, initial_covariance, ...
                           config, parameters)
    % FILTERPASS Run the EKF once against the scenario truth.
    %   pass = coa.sim.internal.estimate.filterPass(stream, scenario, initial_state, ...
    %       initial_covariance, config, parameters)
    % propagates the pulsating state and covariance to each measurement time,
    % simulates the observation and applies the EKF update, then coasts from
    % the last update to the end of the scenario. Each predicted covariance is
    % widened for the tether's curvature before it is used. The measurement
    % noise comes from stream, a RandStream. pass has fields
    %   segments      1x(K+1) cell of ode113 solutions; segments{k} ends at
    %                 measurement k and segments{K+1} coasts to the end (empty
    %                 when the last measurement is at the end), without the
    %                 curvature term
    %   updates       Kx1 struct array from measurementUpdate (pulsating)
    %   reported      Kx1 updates in fixed-scale rotating coordinates
    %   final_packed  [x; P(:)] at the end of the scenario, with that term
    %                 after a coast
    % coa.sim.runFilter and coa.sim.runMonteCarlo share this loop.
    arguments
        stream (1, 1) RandStream
        scenario (1, 1) struct
        initial_state (18, 1) double
        initial_covariance (18, 18) double
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
    end
    import coa.filter.packStateCovariance
    import coa.sim.internal.estimate.measurementUpdate
    import coa.sim.internal.report.reportingUpdate

    % Sensor noise in the configuration's length and speed units, and the
    % angular rows the update wraps: both fixed over the run.
    sensing.covariances = coa.meas.covariances(config.length_scale, ...
                                               config.length_scale / config.time_scale);
    [~, sensing.angle_rows] = coa.meas.groups(config.measurement_sensors);

    times = config.measurement_times;
    pass.segments = cell(1, numel(times) + 1);
    packed_state = packStateCovariance(initial_state, initial_covariance);
    previous_time = 0;
    for k = 1:numel(times)
        time = times(k);
        solution = propagateSegment(packed_state, [previous_time, time], ...
                                    config, parameters);

        % Simulate the measurement from truth, update, and restart from the
        % posterior.
        truth_state = deval(scenario.truth_solution, time);
        packed_prior = addTetherCurvature(solution.y(:, end), config.mass_2_fraction);
        update = measurementUpdate(stream, packed_prior, truth_state, ...
                                   sensing, config, parameters, time);
        pass.segments{k} = solution;
        pass.updates(k, 1) = update;
        pass.reported(k, 1) = reportingUpdate(update, time, parameters);
        packed_state = packStateCovariance(update.posterior_state, ...
                                           update.posterior_covariance);
        previous_time = time;
    end

    % Coast from the last update to the end of the scenario.
    if previous_time < config.duration
        solution = propagateSegment(packed_state, ...
                                    [previous_time, config.duration], ...
                                    config, parameters);
        pass.segments{end} = solution;
        packed_state = addTetherCurvature(solution.y(:, end), config.mass_2_fraction);
    end
    pass.final_packed = packed_state;
end

function solution = propagateSegment(packed, time_span, config, parameters)
    % PROPAGATESEGMENT Integrate the filter's state and covariance over a segment.
    %   packed is the 342x1 [x; P(:)] at time_span(1), and solution the ode113
    %   struct to time_span(2), in solver time.
    import coa.sim.internal.estimate.filterOdeOptions
    import coa.sim.internal.estimate.filterRhs
    process_noise = config.process_noise;
    rhs = @(time, y) filterRhs(time, y, config, parameters, process_noise);
    options = filterOdeOptions(packed, diff(time_span), config.mass_2_fraction, ...
                               process_noise);
    solution = coa.util.integrateToEnd(rhs, time_span, packed, options);
end

function packed = addTetherCurvature(packed, eta)
    % ADDTETHERCURVATURE Widen a predicted covariance for the tether's curvature.
    %   packed is the 342x1 [x; P(:)] at the end of a propagation segment and
    %   eta the body 2 mass fraction (eq:pf-curvature-split).
    [state, covariance] = coa.filter.unpackStateCovariance(packed);
    addition = coa.filter.tetherCurvatureCovariance(state, covariance, eta);
    packed = coa.filter.packStateCovariance(state, covariance + addition);
end
