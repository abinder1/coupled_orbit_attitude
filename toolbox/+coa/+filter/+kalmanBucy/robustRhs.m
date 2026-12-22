% Copyright (c) 2026 Andrew Binder

function [derivative, state, covariance] = ...
        robustRhs(time, packed, record, dynamics, measurement_model)
    % ROBUSTRHS Robust (pathwise) form of the extended Kalman-Bucy filter.
    %   derivative = coa.filter.kalmanBucy.robustRhs(time, packed, record, ...
    %       dynamics, measurement_model)
    %   returns the rate of packed = [xi; P(:)], where xi = x-hat - K z~ is
    %   the robust state of Clark (1978). With K = P H' R^-1 and a constant
    %   H and R, the substitution removes the white-noise term K dz from the
    %   estimate equation, leaving an ordinary ODE driven by the continuous
    %   measurement record (eq:kb-robust):
    %       x-hat  = xi + K z~(t)
    %       xi-dot = f(x-hat) - K [h(x-hat) - c(t)] - K-dot z~(t)
    %       P-dot  = F P + P F' + W - P H' R^-1 H P          (eq:riccati)
    %       K-dot  = P-dot H' R^-1
    %   so built-in solvers (ode15s, ode45) can integrate the filter.
    %
    %   The record is re-referenced to avoid cancellation: z~(t) is the
    %   integrated measurement minus the integral of a known reference
    %   prediction c(t), z~(t) = z(t) - int_0^t c ds, so that
    %   dz - h dt = dz~ - (h - c) dt. Any c works; c = H x_ref(t) along a
    %   trajectory near the estimate keeps K z~ small. c = 0 gives the
    %   plain record.
    %
    %   [derivative, state, covariance] = coa.filter.kalmanBucy.robustRhs(___)
    %   also returns the estimate x-hat and the symmetrized P at time.
    %
    %   Inputs:
    %     time               Scalar time, in the unit dynamics expects.
    %     packed             (n + n^2)-by-1 [xi; P(:)].
    %     record             Handle, [offset_record, reference_rate] =
    %                        record(time): the m-by-1 re-referenced record z~
    %                        and the m-by-1 reference prediction c, both
    %                        continuous in time.
    %     dynamics           [f, F, W] = dynamics(t, x), as in
    %                        coa.filter.kalmanBucy.rate.
    %     measurement_model  [h, H, R] = measurement_model(x), with R the noise
    %                        power spectral density. H and R must not depend on
    %                        the state or time (a linear, time-invariant sensor);
    %                        the robust form relies on it.
    %
    %   Implements eq:kb-robust, eq:riccati (docs/derivations/ekf_equations.tex).
    arguments
        time (1, 1) double {mustBeReal, mustBeFinite}
        packed (:, 1) double {mustBeReal, mustBeFinite}
        record (1, 1) function_handle
        dynamics (1, 1) function_handle
        measurement_model (1, 1) function_handle
    end
    %| pragma Justify(metric, "parameters", "ODE right-hand side");

    % packed holds n + n^2 entries.
    n = round((sqrt(1 + 4 * numel(packed)) - 1) / 2);
    if n + n^2 ~= numel(packed)
        error('coa:filter:kalmanBucy:SizeMismatch', ...
              'packed must hold n + n^2 entries, [xi; P(:)].');
    end
    robust_state = packed(1:n);
    covariance = reshape(packed(n + 1:end), n, n);
    covariance = (covariance + covariance') / 2;

    % H and R are constant, so evaluating them at xi is as good as at x-hat.
    [~, measurement_jacobian, noise_density] = measurement_model(robust_state);
    gain = (noise_density \ (measurement_jacobian * covariance))';

    % Recover the estimate, then the filter rates at it.
    [offset_record, reference_rate] = record(time);
    state = robust_state + gain * offset_record;
    [state_rate, covariance_rate] = ...
        coa.filter.kalmanBucy.rate(time, state, covariance, dynamics, ...
                                   measurement_model);
    [predicted, ~, ~] = measurement_model(state);

    % K-dot = P-dot H' R^-1 for constant H and R.
    gain_rate = (noise_density \ (measurement_jacobian * covariance_rate))';
    robust_rate = state_rate - gain * (predicted - reference_rate) - ...
                  gain_rate * offset_record;
    derivative = [robust_rate; covariance_rate(:)];
end
