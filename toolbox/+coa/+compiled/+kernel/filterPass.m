% Copyright (c) 2026 Andrew Binder

function [updates, samples, final_packed] = filterPass(inputs, start_packed, draws)
    % FILTERPASS Run the EKF once over a scenario, from numbers alone.
    %   [updates, samples, final_packed] = coa.compiled.kernel.filterPass( ...
    %       inputs, start_packed, draws)
    % propagates the pulsating state and covariance to each of the K measurement
    % times, simulates the observation, applies the EKF update, and coasts from
    % the last update to the end. Each predicted covariance is widened for the
    % tether's curvature before it is used.
    %   inputs        coa.sim.internal.estimate.passInputs output
    %   start_packed  342x1 [x; P(:)] at time 0
    %   draws         MxK standard normal, the noise of the M measurement rows
    %   updates       Kx1 coa.sim.internal.estimate.updateFromDraw structs
    %   samples       342xNx(K+1) packed states at N = inputs.sample_count evenly
    %                 spaced times of each segment, ends included, without the
    %                 curvature term; the last page is zero when there is no coast
    %   final_packed  [x; P(:)] at the end, with that term after a coast
    times = inputs.times;
    count = numel(times);
    samples = zeros(342, inputs.sample_count, count + 1);
    [samples(:, :, 1), first] = propagateAndUpdate(1, start_packed, 0, inputs, draws);
    updates = repmat(first, count, 1);
    for k = 2:count
        [samples(:, :, k), updates(k)] = ...
            propagateAndUpdate(k, posterior(updates(k - 1)), times(k - 1), ...
                               inputs, draws);
    end

    % Coast from the last update to the end of the scenario.
    final_packed = posterior(updates(count));
    if times(count) < inputs.duration
        samples(:, :, count + 1) = propagate(final_packed, ...
                                             [times(count), inputs.duration], ...
                                             inputs.sample_count, inputs.model);
        final_packed = addTetherCurvature(samples(:, end, count + 1), ...
                                          inputs.model.tether.eta);
    end
end

function [samples, update] = propagateAndUpdate(k, packed, start_time, inputs, draws)
    % Propagate packed from start_time to measurement k, and update there.
    time = inputs.times(k);
    model = inputs.model;
    samples = propagate(packed, [start_time, time], inputs.sample_count, model);
    prior = addTetherCurvature(samples(:, end), model.tether.eta);
    at_epoch = coa.frame.epochParameters(model.parameters, time);
    J = coa.sim.internal.report.reportingJacobian(time, at_epoch);
    update = coa.sim.internal.estimate.updateFromDraw(draws(:, k), prior, ...
                                                      inputs.truth_states(:, k), ...
                                                      inputs.plan, J, ...
                                                      inputs.max_iterations);
end

function packed = posterior(update)
    % An update's result as the next segment's start.
    packed = coa.filter.packStateCovariance(update.posterior_state, ...
                                            update.posterior_covariance);
end

function samples = propagate(packed, span, sample_count, model)
    % The packed state and covariance at sample_count times over span.
    options = coa.sim.internal.estimate.filterOdeOptions(packed, span(2) - span(1), ...
                                                         model.tether.eta, ...
                                                         model.process_noise);
    tolerance = coa.sim.internal.estimate.packHalf(options.AbsTol);
    half_options = odeset('RelTol', options.RelTol, 'AbsTol', tolerance);
    rhs = @(time, half) coa.sim.internal.estimate.filterRate(time, half, model);
    times = linspace(span(1), span(2), sample_count);
    start = coa.sim.internal.estimate.packHalf(packed);
    halves = coa.compiled.sampleToEnd(rhs, times, start, half_options);
    samples = zeros(342, sample_count);
    for k = 1:sample_count
        [state, covariance] = coa.sim.internal.estimate.unpackHalf(halves(:, k));
        samples(:, k) = coa.filter.packStateCovariance(state, covariance);
    end
end

function packed = addTetherCurvature(packed, eta)
    % Widen a predicted covariance for the tether's curvature
    % (eq:pf-curvature-split); eta is the body 2 mass fraction.
    [state, covariance] = coa.filter.unpackStateCovariance(packed);
    addition = coa.filter.tetherCurvatureCovariance(state, covariance, eta);
    packed = coa.filter.packStateCovariance(state, covariance + addition);
end
