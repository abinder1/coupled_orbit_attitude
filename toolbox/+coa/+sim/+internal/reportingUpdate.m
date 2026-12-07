% Copyright (c) 2026 Andrew Binder

function update = reportingUpdate(update, time, config)
    % REPORTINGUPDATE Express a measurement update in fixed-scale rotating coordinates.
    %   Implements eq:pf-reporting-map (docs/derivations/pulsating_filter.tex).
    arguments
        update (1, 1) struct
        time (1, 1) double
        config (1, 1) coa.sim.ScenarioConfig
    end
    import coa.sim.internal.reportingJacobian
    J = reportingJacobian(time, config);
    update.truth_state = J * update.truth_state;
    update.prior_state = J * update.prior_state;
    update.posterior_state = J * update.posterior_state;
    update.posterior_covariance = J * update.posterior_covariance * J';
    update.gain = J * update.gain;
end
