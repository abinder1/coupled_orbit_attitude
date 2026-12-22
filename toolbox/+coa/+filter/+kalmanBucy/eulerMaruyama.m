% Copyright (c) 2026 Andrew Binder

function [states, covariances, info] = ...
        eulerMaruyama(times, initial_state, initial_covariance, record, ...
                      dynamics, measurement_model, step)
    % EULERMARUYAMA Kalman-Bucy filter by the Euler-Maruyama method.
    %   [states, covariances] = coa.filter.kalmanBucy.eulerMaruyama(times, ...
    %       initial_state, initial_covariance, record, dynamics, ...
    %       measurement_model, step)
    %   integrates the extended Kalman-Bucy filter as the stochastic
    %   differential equation it is, with a fixed step h (eq:kb-euler-maruyama):
    %       x-hat += f h + K (dz~ + c-bar h - h(x-hat) h),   K = P H' R^-1
    %       P     += (F P + P F' + W - P H' R^-1 H P) h       (eq:riccati)
    %   with dz~ the record increment over the step and c-bar the mean
    %   reference rate (trapezoid rule). The noise enters additively (K does
    %   not depend on x-hat), so the method converges with strong order one.
    %   It is explicit: it is stable only while h lambda_max(H P H' R^-1)
    %   stays below about 2, which a large prior violates by orders of
    %   magnitude. It stops with an error when P stops being positive
    %   definite or anything turns non-finite.
    %
    %   [___, info] = coa.filter.kalmanBucy.eulerMaruyama(___) also returns
    %     nfevals   Dynamics evaluations (one per step).
    %     nsteps    Number of steps.
    %     seconds   Wall-clock time.
    %
    %   Inputs and outputs as in coa.filter.kalmanBucy.splitStep.
    %
    %   Errors with coa:filter:kalmanBucy:Diverged when the iteration blows up.
    %
    %   Implements eq:kb-euler-maruyama, eq:riccati
    %   (docs/derivations/ekf_equations.tex).
    arguments
        times (1, :) double {mustBeReal, mustBeFinite, mustBeNonempty}
        initial_state (:, 1) double {mustBeReal, mustBeFinite}
        initial_covariance (:, :) double {mustBeReal, mustBeFinite}
        record (1, 1) function_handle
        dynamics (1, 1) function_handle
        measurement_model (1, 1) function_handle
        step (1, 1) double {mustBeReal, mustBePositive}
    end
    %| pragma Justify(metric, "parameters", "filter inputs");
    %| pragma Justify(metric, "function_length", "mostly help");

    grid = coa.filter.kalmanBucy.internal.stepGrid(times, step);
    n = numel(initial_state);
    state = initial_state;
    covariance = (initial_covariance + initial_covariance') / 2;

    states = zeros(n, numel(times));
    covariances = zeros(n, n, numel(times));
    states(:, 1) = state;
    covariances(:, :, 1) = covariance;
    info = struct('nfevals', 0, 'nsteps', numel(grid) - 1, 'seconds', 0);
    timer = tic;

    output = 2;
    [record_start, rate_start] = record(grid(1));
    for k = 1:numel(grid) - 1
        width = grid(k + 1) - grid(k);
        [record_end, rate_end] = record(grid(k + 1));

        % Rates at the left end of the step (explicit Euler).
        [state_rate, covariance_rate, gain] = ...
            coa.filter.kalmanBucy.rate(grid(k), state, covariance, dynamics, ...
                                       measurement_model);
        [predicted, ~, ~] = measurement_model(state);
        innovation = record_end - record_start + ...
                     ((rate_start + rate_end) / 2 - predicted) * width;
        state = state + state_rate * width + gain * innovation;
        covariance = covariance + covariance_rate * width;
        info.nfevals = info.nfevals + 1;

        % Stop as soon as the iteration leaves the positive definite cone.
        [~, not_positive] = chol(covariance);
        if not_positive || ~all(isfinite(state))
            error('coa:filter:kalmanBucy:Diverged', ...
                  ['Euler-Maruyama diverged at t = %g (step %g); reduce ' ...
                   'the step below 2 / lambda_max(H P H'' R^-1).'], ...
                  grid(k + 1), width);
        end

        if output <= numel(times) && abs(grid(k + 1) - times(output)) <= ...
                1e-9 * max(1, abs(times(output)))
            states(:, output) = state;
            covariances(:, :, output) = covariance;
            output = output + 1;
        end
        record_start = record_end;
        rate_start = rate_end;
    end
    info.seconds = toc(timer);
end
