% Copyright (c) 2026 Andrew Binder

function update = updateFromDraw(draw, packed_prior, truth_state, plan, ...
                                 rotating_jacobian, max_iterations)
    % UPDATEFROMDRAW Simulate one noisy observation and apply the EKF update.
    %   update = coa.sim.internal.estimate.updateFromDraw(draw, packed_prior, ...
    %       truth_state, plan, rotating_jacobian, max_iterations)
    % is coa.sim.internal.estimate.updateFromDraw, which documents update,
    % for a caller that drew the noise: draw is Mx1 standard normal. plan is the
    % M-row coa.meas.plan with its noise, and rotating_jacobian the 18x18 map
    % from the pulsating state to the rotating one the sensors see.
    model = @(state) sense(state, plan, rotating_jacobian);
    [observation, noise_chol] = ...
        coa.sim.internal.estimate.simulateObservation(draw, model, truth_state);
    [prior_state, prior_covariance] = coa.filter.unpackStateCovariance(packed_prior);
    [posterior_state, posterior_covariance, info] = ...
        coa.filter.ekfUpdate(prior_state, prior_covariance, observation, ...
                             model, "angle_rows", plan.angle_rows, ...
                             "max_iterations", max_iterations);

    update = info;
    update.truth_state = truth_state;
    update.prior_state = prior_state;
    update.posterior_state = posterior_state;
    update.posterior_covariance = posterior_covariance;
    update.noise_chol = noise_chol;
end

function [measurement, jacobian, noise] = sense(state, plan, rotating_jacobian)
    % The sensors on a pulsating state (eq:pf-measurement-chain-rule).
    rotating = rotating_jacobian * state;
    noise = plan.noise;
    if nargout > 1
        [measurement, jacobian] = coa.meas.evaluatePlan(plan, rotating);
        jacobian = jacobian * rotating_jacobian;
    else
        measurement = coa.meas.evaluatePlan(plan, rotating);
    end
end
