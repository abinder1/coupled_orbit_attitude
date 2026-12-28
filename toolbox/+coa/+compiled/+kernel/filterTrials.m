% Copyright (c) 2026 Andrew Binder

function trials = filterTrials(inputs, starts, covariance, draws)
    % FILTERTRIALS Run the EKF over the same scenario from many initial estimates.
    %   trials = coa.compiled.kernel.filterTrials(inputs, starts, covariance, draws)
    % runs coa.compiled.kernel.filterPass once per column of starts (18xN initial
    % states), all with the 18x18 initial covariance. inputs is
    % coa.sim.internal.estimate.passInputs output and draws is MxKxN: page n is
    % the noise of the M rows of the K updates of trial
    % n. The trials share nothing, so compiled code runs them on every core;
    % MATLAB runs them one by one. trials has fields, in fixed-scale rotating
    % coordinates where they are states:
    %   errors        18xKxN truth minus estimate after each update
    %   covariances   18x18xKxN estimate covariance after each update
    %   innovations   MxKxN, and residuals, the same size, after the fit
    %   converged     KxN whether the iterated update converged
    %   final_states  18xN pulsating estimate at the end of the scenario
    trial_count = size(starts, 2);
    update_count = numel(inputs.times);
    row_count = size(inputs.plan.noise, 1);
    errors = zeros(18, update_count, trial_count);
    covariances = zeros(18, 18, update_count, trial_count);
    innovations = zeros(row_count, update_count, trial_count);
    residuals = zeros(row_count, update_count, trial_count);
    converged = false(update_count, trial_count);
    final_states = zeros(18, trial_count);
    maps = coa.compiled.kernel.reportingMaps(inputs.times, ...
                                             inputs.model.parameters);

    % A limit of 0 workers keeps MATLAB from opening a parallel pool.
    workers = 0;
    if ~coder.target('MATLAB')
        workers = 64;
    end
    parfor (n = 1:trial_count, workers)
        packed = coa.filter.packStateCovariance(starts(:, n), covariance);
        [updates, ~, final_packed] = ...
            coa.compiled.kernel.filterPass(inputs, packed, draws(:, :, n));
        result = collect(updates, maps, row_count);
        errors(:, :, n) = result.errors;
        covariances(:, :, :, n) = result.covariances;
        innovations(:, :, n) = result.innovations;
        residuals(:, :, n) = result.residuals;
        converged(:, n) = result.converged;
        final_states(:, n) = final_packed(1:18);
    end
    trials = struct('errors', errors, 'covariances', covariances, ...
                    'innovations', innovations, 'residuals', residuals, ...
                    'converged', converged, 'final_states', final_states);
end

function result = collect(updates, maps, row_count)
    % One trial's updates as arrays, states mapped as mapUpdate does.
    count = numel(updates);
    result = struct('errors', zeros(18, count), ...
                    'covariances', zeros(18, 18, count), ...
                    'innovations', zeros(row_count, count), ...
                    'residuals', zeros(row_count, count), ...
                    'converged', false(count, 1));
    for k = 1:count
        J = maps(:, :, k);
        update = updates(k);
        result.errors(:, k) = J * update.truth_state - J * update.posterior_state;
        result.covariances(:, :, k) = J * update.posterior_covariance * J';
        result.innovations(:, k) = update.innovation;
        result.residuals(:, k) = update.residual;
        result.converged(k) = update.converged;
    end
end
