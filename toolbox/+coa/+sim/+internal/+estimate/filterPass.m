% Copyright (c) 2026 Andrew Binder

function pass = filterPass(stream, scenario, initial_state, initial_covariance, ...
                           config, parameters, sample_count)
    % FILTERPASS Run the EKF once against the scenario truth.
    %   pass = coa.sim.internal.estimate.filterPass(stream, scenario, initial_state, ...
    %       initial_covariance, config, parameters, sample_count)
    % propagates the pulsating state and covariance to each measurement time,
    % simulates the observation and applies the EKF update, then coasts from
    % the last update to the end of the scenario. Each predicted covariance is
    % widened for the tether's curvature before it is used. The measurement
    % noise comes from stream, a RandStream. pass has fields
    %   samples       342xNx(K+1) packed states at N = sample_count (default 2)
    %                 evenly spaced times of each segment, ends included,
    %                 without the curvature term; segment k ends at measurement
    %                 k and the last coasts to the end (zero when the last
    %                 measurement is at the end)
    %   updates       Kx1 struct array from updateFromDraw (pulsating)
    %   reported      Kx1 updates in fixed-scale rotating coordinates
    %   final_packed  [x; P(:)] at the end of the scenario, with that term
    %                 after a coast
    % coa.sim.runMonteCarlo runs the same pass (coa.compiled.kernel.filterPass).
    arguments
        stream (1, 1) RandStream
        scenario (1, 1) struct
        initial_state (18, 1) double
        initial_covariance (18, 18) double
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
        sample_count (1, 1) double {mustBeInteger, ...
                                    mustBeGreaterThanOrEqual(sample_count, 2)} = 2
    end
    %| pragma Justify(metric, "parameters", "random stream input");
    import coa.sim.internal.estimate.passInputs
    import coa.sim.internal.report.mapUpdate

    % All the noise at once: column k is what update k would have drawn.
    inputs = passInputs(scenario, config, parameters, sample_count);
    times = inputs.times;
    draws = randn(stream, size(inputs.plan.noise, 1), numel(times));
    packed = coa.filter.packStateCovariance(initial_state, initial_covariance);
    [pass.updates, pass.samples, pass.final_packed] = ...
        coa.compiled.call("filterPass", inputs, packed, draws);
    maps = coa.compiled.call("reportingMaps", times, parameters);
    for k = numel(times):-1:1
        pass.reported(k, 1) = mapUpdate(pass.updates(k), maps(:, :, k));
    end
end
