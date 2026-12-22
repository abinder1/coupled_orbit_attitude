% Copyright (c) 2026 Andrew Binder

function [states, covariances, info] = ...
        splitStep(times, initial_state, initial_covariance, record, ...
                  dynamics, measurement_model, step)
    % SPLITSTEP Kalman-Bucy filter by Strang splitting, exact measurement.
    %   [states, covariances] = coa.filter.kalmanBucy.splitStep(times, ...
    %       initial_state, initial_covariance, record, dynamics, ...
    %       measurement_model, step)
    %   integrates the extended Kalman-Bucy filter with a fixed step by Strang
    %   splitting (eq:kb-split): half a step of the dynamics alone,
    %       x-hat-dot = f(x-hat),  P-dot = F P + P F' + W   (eq:lyapunov)
    %   integrated by ode45; then the measurement alone over the full step,
    %   solved exactly; then another half step of dynamics. With the state
    %   frozen, the measurement flow over [t, t + h] is a discrete update
    %   with the mean measurement rate and noise covariance R / h:
    %       y      = (z~(t + h) - z~(t)) / h + c-bar
    %       K      = P H' (H P H' + R / h)^-1
    %       x-hat += K (y - h(x-hat)),
    %       P      = (I - K H) P (I - K H)' + K (R / h) K'   (Joseph form)
    %   where c-bar is the mean reference rate (trapezoid rule). The
    %   measurement step is stable for any h and keeps P positive definite,
    %   so the large transient needs no stiff solver; the splitting error is
    %   second order in h. Consecutive dynamics half steps are merged, so
    %   each step costs one ode45 call.
    %
    %   [___, info] = coa.filter.kalmanBucy.splitStep(___) also returns
    %     nfevals   Dynamics evaluations (summed over the ode45 calls).
    %     nsteps    Number of splitting steps.
    %     seconds   Wall-clock time.
    %
    %   Inputs:
    %     times               1-by-N increasing output times, times(1) the
    %                         start; each must lie on the step grid
    %                         times(1) + k * step.
    %     initial_state       n-by-1 x-hat at times(1).
    %     initial_covariance  n-by-n P at times(1), symmetric positive definite.
    %     record, dynamics, measurement_model
    %                         As in coa.filter.kalmanBucy.robustRhs (H and R
    %                         constant, R a power spectral density).
    %     step                Positive scalar step h, in the time unit.
    %
    %   Outputs:
    %     states       n-by-N estimates x-hat at times.
    %     covariances  n-by-n-by-N symmetrized covariances at times.
    %
    %   Implements eq:kb-split, eq:lyapunov (docs/derivations/ekf_equations.tex).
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
    [~, measurement_jacobian, noise_density] = measurement_model(initial_state);
    identity = eye(n);
    ode_options = odeset('RelTol', 1e-10, ...
                         'AbsTol', [1e-12 * ones(n, 1); 1e-26 * ones(n^2, 1)]);
    lyapunov = @(t, y) lyapunovRate(t, y, n, dynamics);

    states = zeros(n, numel(times));
    covariances = zeros(n, n, numel(times));
    states(:, 1) = initial_state;
    covariances(:, :, 1) = (initial_covariance + initial_covariance') / 2;
    info = struct('nfevals', 0, 'nsteps', numel(grid) - 1, 'seconds', 0);
    timer = tic;

    % First half step of dynamics.
    packed = [initial_state; initial_covariance(:)];
    midpoint = (grid(1) + grid(2)) / 2;
    [~, packed, info] = advance(lyapunov, grid(1), midpoint, packed, ode_options, info);
    output = 2;
    for k = 1:numel(grid) - 1
        width = grid(k + 1) - grid(k);

        % Measurement over [grid(k), grid(k + 1)], applied at the midpoint.
        [record_start, rate_start] = record(grid(k));
        [record_end, rate_end] = record(grid(k + 1));
        state = packed(1:n);
        covariance = reshape(packed(n + 1:end), n, n);
        mean_rate = (record_end - record_start) / width + (rate_start + rate_end) / 2;
        [predicted, ~, ~] = measurement_model(state);
        step_noise = noise_density / width;
        innovation_covariance = measurement_jacobian * covariance * ...
                                measurement_jacobian' + step_noise;
        gain = (innovation_covariance \ (measurement_jacobian * covariance))';
        state = state + gain * (mean_rate - predicted);
        reduction = identity - gain * measurement_jacobian;
        covariance = reduction * covariance * reduction' + gain * step_noise * gain';
        packed = [state; covariance(:)];

        % Dynamics to the next midpoint (merged half steps), or to the end.
        if k < numel(grid) - 1
            stop = grid(k + 1) + (grid(k + 2) - grid(k + 1)) / 2;
        else
            stop = grid(k + 1);
        end
        [solution, packed, info] = advance(lyapunov, grid(k) + width / 2, stop, ...
                                           packed, ode_options, info);

        % The grid point lies inside this dynamics segment.
        if output <= numel(times) && abs(grid(k + 1) - times(output)) <= ...
                1e-9 * max(1, abs(times(output)))
            value = deval(solution, grid(k + 1));
            states(:, output) = value(1:n);
            matrix = reshape(value(n + 1:end), n, n);
            covariances(:, :, output) = (matrix + matrix') / 2;
            output = output + 1;
        end
    end
    info.seconds = toc(timer);
end

function [solution, packed, info] = advance(lyapunov, start, stop, packed, ...
                                            ode_options, info)
    % One ode45 call of the dynamics-only flow from start to stop.
    %| pragma Justify(metric, "parameters", "solver inputs");
    solution = ode45(lyapunov, [start, stop], packed, ode_options);
    packed = solution.y(:, end);
    info.nfevals = info.nfevals + solution.stats.nfevals;
end

function derivative = lyapunovRate(time, packed, n, dynamics)
    % [f; F P + P F' + W]: the filter flow with no measurement (eq:lyapunov).
    state = packed(1:n);
    covariance = reshape(packed(n + 1:end), n, n);
    [state_rate, jacobian, process_density] = dynamics(time, state);
    covariance_rate = jacobian * covariance + covariance * jacobian' + process_density;
    covariance_rate = (covariance_rate + covariance_rate') / 2;
    derivative = [state_rate; covariance_rate(:)];
end
