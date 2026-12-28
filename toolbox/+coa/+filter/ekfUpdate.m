% Copyright (c) 2026 Andrew Binder

function [state, covariance, info] = ekfUpdate(prior_state, prior_covariance, ...
                                               observation, measurement_model, opts)
    % EKFUPDATE Joseph-form (iterated) extended Kalman filter measurement update.
    %   [state, covariance, info] = coa.filter.ekfUpdate(prior_state, ...
    %       prior_covariance, observation, measurement_model) corrects the
    %   n-by-1 prior estimate x^- and its n-by-n symmetric covariance P^- with
    %   the m-by-1 observation z, returning the posterior x^+ and symmetrized
    %   P^+. It uses no truth or random numbers, so it serves real data too.
    %
    %   measurement_model is a side-effect-free handle [h, H, R] = model(x)
    %   giving the m-by-1 prediction, the m-by-n Jacobian dh/dx and the m-by-m
    %   noise covariance in observation's row order, frame and units. It is
    %   called at the prior, at each later iterate and (h only) at x^+.
    %   For coa.meas.models: @(x) coa.meas.models(x, sensors, covs).
    %
    %   Name-value options:
    %     angle_rows      Angular rows whose innovation and residual wrap to
    %                     [-pi, pi), so the atan2 branch cut gives no spurious
    %                     2*pi innovation. Default: none.
    %     max_iterations  Relinearizations about the latest iterate (iterated
    %                     EKF); default 1, the ordinary EKF. Stops early once
    %                     step'*inv(P^-)*step < 1e-6 (1e-3 prior sigma).
    %
    %   info holds the first-iteration innovation (wrapped) and
    %   innovation_covariance S, the final gain K, the post-fit residual
    %   z - h(x^+) (wrapped), residual_covariance R - H*P^+*H' (optimal gain,
    %   final H), the number of iterations and converged, whether the last step
    %   met that stopping test (false for max_iterations 1, which has none);
    %   see docs/derivations/ekf_health_diagnostics.tex. A non-positive-definite
    %   S raises coa:filter:ekfUpdate:SingularInnovationCovariance; a zero-row
    %   measurement returns the prior unchanged.
    %
    %   Implements eq:pf-iekf-iteration, eq:pf-iekf-stop, eq:pf-joseph-update
    %   (docs/derivations/pulsating_filter.tex); the equations are listed in
    %   docs/guides/pulsating_filter_math.md, section 11.
    arguments
        prior_state (:, 1) double {mustBeFinite}
        prior_covariance (:, :) double {mustBeFinite}
        observation (:, 1) double {mustBeFinite}
        measurement_model (1, 1) function_handle
        opts.angle_rows (:, 1) double {mustBeInteger, mustBePositive} = zeros(0, 1)
        opts.max_iterations (1, 1) double {mustBeInteger, mustBePositive} = 1
    end
    %| pragma Justify(metric, "parameters", "minimum inputs");

    state_count = numel(prior_state);
    if ~isequal(size(prior_covariance), [state_count, state_count])
        error('coa:filter:ekfUpdate:SizeMismatch', ...
              'prior_covariance must be %d-by-%d to match prior_state.', ...
              state_count, state_count);
    end

    % Linearize about the prior and check the model's sizes once.
    prior_fit = struct();
    [prior_fit.predicted, prior_fit.jacobian, prior_fit.noise_covariance] = ...
        measurement_model(prior_state);
    checkSizes(observation, prior_fit, state_count, opts.angle_rows);

    pass = iterateUpdate(prior_state, prior_covariance, observation, ...
                         measurement_model, prior_fit, opts);
    state = pass.state;

    % Joseph form with the final gain and Jacobian, symmetrized for roundoff.
    correction = eye(state_count) - pass.gain * pass.jacobian;
    covariance = correction * prior_covariance * correction' + ...
                 pass.gain * pass.noise_covariance * pass.gain';
    covariance = (covariance + covariance') / 2;

    % Post-fit residual and its covariance, for the health diagnostics.
    postfit = observation - measurement_model(state);

    info.innovation = pass.innovation;
    info.innovation_covariance = pass.innovation_covariance;
    info.gain = pass.gain;
    info.residual = wrapRows(postfit, opts.angle_rows);
    info.residual_covariance = pass.noise_covariance - ...
                               pass.jacobian * covariance * pass.jacobian';
    info.iterations = pass.iterations;
    info.converged = pass.converged;
end

function checkSizes(observation, prior_fit, state_count, angle_rows)
    % CHECKSIZES Reject a model output or angle_rows that does not fit.
    %   prior_fit holds the model's predicted, jacobian and noise_covariance
    %   at the prior; all must match observation's m rows and the n states.
    measurement_count = numel(prior_fit.predicted);
    if numel(observation) ~= measurement_count || ...
            ~isequal(size(prior_fit.jacobian), [measurement_count, state_count]) || ...
            ~isequal(size(prior_fit.noise_covariance), ...
                     [measurement_count, measurement_count])
        error('coa:filter:ekfUpdate:SizeMismatch', ...
              ['observation (%d rows), Jacobian, and noise covariance must ' ...
               'match the %d-row measurement model output and the %d-state ' ...
               'estimate.'], numel(observation), measurement_count, state_count);
    end

    if any(angle_rows > measurement_count)
        error('coa:filter:ekfUpdate:SizeMismatch', ...
              'angle_rows must not exceed the %d measurement rows.', ...
              measurement_count);
    end
end

function pass = iterateUpdate(prior_state, prior_covariance, observation, ...
                              measurement_model, prior_fit, opts)
    % ITERATEUPDATE Relinearize about the latest iterate eta (eq:pf-iekf-iteration).
    %   Starts at the prior, so the first pass is the ordinary EKF update.
    %   pass has fields state (last iterate), gain, jacobian and
    %   noise_covariance (final iteration), innovation and
    %   innovation_covariance (first iteration), iterations and converged
    %   (whether the last step met eq:pf-iekf-stop).
    STEP_TOLERANCE = 1e-6;  % squared Mahalanobis step, (1e-3 sigma)^2
    predicted_measurement = prior_fit.predicted;
    jacobian = prior_fit.jacobian;
    noise_covariance = prior_fit.noise_covariance;
    iterate = prior_state;
    converged = false;
    gain = zeros(numel(prior_state), numel(observation));
    first_innovation = zeros(size(observation));
    first_covariance = zeros(numel(observation));
    for iteration = 1:opts.max_iterations
        if iteration > 1
            [predicted_measurement, jacobian, noise_covariance] = ...
                measurement_model(iterate);
        end

        % At the prior (iteration 1) the extra term is zero: nu = z - h(x^-).
        residual = wrapRows(observation - predicted_measurement, opts.angle_rows);
        innovation = residual - jacobian * (prior_state - iterate);
        cross_covariance = jacobian * prior_covariance;
        innovation_covariance = cross_covariance * jacobian' + noise_covariance;

        [~, not_positive_definite] = chol(innovation_covariance);
        if not_positive_definite
            error('coa:filter:ekfUpdate:SingularInnovationCovariance', ...
                  'The innovation covariance is not positive definite.');
        end

        % K = P H' S^-1 = (S \ (H P))' because P and S are symmetric.
        gain = (innovation_covariance \ cross_covariance)';
        next_iterate = prior_state + gain * innovation;
        if iteration == 1
            first_innovation = innovation;
            first_covariance = innovation_covariance;
        end

        % Step size in prior standard deviations (eq:pf-iekf-stop).
        step = next_iterate - iterate;
        iterate = next_iterate;
        if iteration > 1 && step' * (prior_covariance \ step) < STEP_TOLERANCE
            converged = true;
            break
        end
    end

    pass.innovation = first_innovation;
    pass.innovation_covariance = first_covariance;
    pass.state = iterate;
    pass.gain = gain;
    pass.jacobian = jacobian;
    pass.noise_covariance = noise_covariance;
    pass.iterations = iteration;
    pass.converged = converged;
end

function values = wrapRows(values, rows)
    % Wrap the selected rows to [-pi, pi); other rows pass through.
    % values is a column vector and rows indexes into it.
    values(rows) = mod(values(rows) + pi, 2 * pi) - pi;
end
