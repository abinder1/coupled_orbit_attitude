% Copyright (c) 2026 Andrew Binder

function [observation, noise_chol] = simulateObservation(draw, model, truth_state)
    % SIMULATEOBSERVATION Noisy measurement of the truth state.
    %   [observation, noise_chol] = ...
    %       coa.sim.internal.estimate.simulateObservation(draw, model, truth_state)
    %   evaluates [h, ~, R] = model(truth_state), a measurement model with its
    %   m-by-m noise covariance R, and returns the m-by-1 observation
    %   h + L * draw, with L = noise_chol the lower Cholesky factor of R. draw is
    %   m-by-1 standard normal, so the noise has covariance L * L' = R. The
    %   caller draws it, from a stream of its own.
    %   Implements eq:pf-simulated-measurement (docs/derivations/pulsating_filter.tex).
    arguments
        draw (:, 1) double
        model (1, 1) function_handle
        truth_state (:, 1) double
    end

    [true_measurement, ~, noise_covariance] = model(truth_state);
    noise_chol = chol(noise_covariance, 'lower');
    observation = true_measurement + noise_chol * draw;
end
