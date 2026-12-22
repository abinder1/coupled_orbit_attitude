% Copyright (c) 2026 Andrew Binder

function [observation, noise_chol] = simulateObservation(stream, model, truth_state)
    % SIMULATEOBSERVATION Noisy measurement of the truth state.
    %   [observation, noise_chol] = ...
    %       coa.sim.internal.estimate.simulateObservation(stream, model, truth_state)
    %   evaluates [h, ~, R] = model(truth_state), a measurement model with its
    %   m-by-m noise covariance R, and returns the m-by-1 observation
    %   h + L * randn, with L = noise_chol the lower Cholesky factor of R, so
    %   the noise has covariance L * L' = R. The draws come from stream, a
    %   RandStream; the global stream is never touched.
    %   Implements eq:pf-simulated-measurement (docs/derivations/pulsating_filter.tex).
    arguments
        stream (1, 1) RandStream
        model (1, 1) function_handle
        truth_state (:, 1) double
    end

    [true_measurement, ~, noise_covariance] = model(truth_state);
    noise_chol = chol(noise_covariance, 'lower');
    observation = true_measurement + noise_chol * randn(stream, size(true_measurement));
end
