% Copyright (c) 2026 Andrew Binder

function [state_rate, covariance_rate, gain] = ...
        rate(time, state, covariance, dynamics, measurement_model)
    % RATE Deterministic rates of the extended Kalman-Bucy filter.
    %   [state_rate, covariance_rate] = coa.filter.kalmanBucy.rate(time, ...
    %       state, covariance, dynamics, measurement_model)
    %   evaluates the continuous-time filter equations at one instant:
    %       state_rate      = f(x, t)                         (drift of x-hat)
    %       covariance_rate = F P + P F' + G Q G' - P H' R^-1 H P   (Riccati)
    %   The full estimate equation also has the stochastic innovation term
    %   K (dz - h dt), which is driven by the measurement record and so is
    %   applied by coa.filter.kalmanBucy.eulerMaruyama, not here.
    %
    %   [___, gain] = coa.filter.kalmanBucy.rate(___) also returns the
    %   Kalman-Bucy gain K = P H' R^-1.
    %
    %   Inputs:
    %     time               Scalar time, in the unit dynamics expects.
    %     state              n-by-1 estimate x-hat.
    %     covariance         n-by-n covariance P, symmetric.
    %     dynamics           Handle, [f, F, W] = dynamics(time, state): the
    %                        n-by-1 drift, its n-by-n Jacobian and the n-by-n
    %                        process-noise density W = G Q G' (state units^2
    %                        per unit time).
    %     measurement_model  Handle, [h, H, R] = measurement_model(state): the
    %                        m-by-1 predicted measurement, its m-by-n Jacobian
    %                        and the m-by-m measurement-noise power spectral
    %                        density R (measurement units^2 times unit time).
    %                        R is a density, not a per-sample variance; a
    %                        sensor sampled every dt with variance R_k gives
    %                        R = R_k * dt (eq:kb-noise-density).
    %
    %   Outputs:
    %     state_rate       n-by-1 f(x-hat, t).
    %     covariance_rate  n-by-n symmetric dP/dt.
    %     gain             n-by-m K = P H' R^-1.
    %
    %   Implements eq:riccati (docs/derivations/ekf_equations.tex).
    arguments
        time (1, 1) double {mustBeReal, mustBeFinite}
        state (:, 1) double {mustBeReal, mustBeFinite}
        covariance (:, :) double {mustBeReal, mustBeFinite}
        dynamics (1, 1) function_handle
        measurement_model (1, 1) function_handle
    end
    %| pragma Justify(metric, "parameters", "ODE right-hand side");

    [state_rate, jacobian, process_density] = dynamics(time, state);
    [~, measurement_jacobian, noise_density] = measurement_model(state);
    coa.filter.kalmanBucy.internal.checkSizes(state, covariance, jacobian, ...
                                              process_density, ...
                                              measurement_jacobian, noise_density);

    % Gain K = P H' R^-1, formed as (R \ (H P))' since P and R are symmetric.
    gain = (noise_density \ (measurement_jacobian * covariance))';

    % Riccati: transport through F, inject W, remove the information rate.
    covariance_rate = jacobian * covariance + covariance * jacobian' + ...
                      process_density - gain * measurement_jacobian * covariance;
    covariance_rate = (covariance_rate + covariance_rate') / 2;
end
