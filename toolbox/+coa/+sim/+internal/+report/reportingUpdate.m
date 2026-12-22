% Copyright (c) 2026 Andrew Binder

function update = reportingUpdate(update, time, parameters)
    % REPORTINGUPDATE Express a measurement update in fixed-scale rotating coordinates.
    %   update = coa.sim.internal.report.reportingUpdate(update, time, parameters)
    % update is the 1x1 struct from coa.sim.internal.estimate.measurementUpdate;
    % its 18x1 states, 18x18 posterior covariance and 18xM gain come back mapped.
    %   Implements eq:pf-reporting-map (docs/derivations/pulsating_filter.tex).
    arguments
        update (1, 1) struct
        time (1, 1) double
        parameters (1, 1) struct
    end
    import coa.sim.internal.report.reportingJacobian

    % States map by J, covariances by J P J', and the gain's state rows by J.
    J = reportingJacobian(time, parameters);
    update.truth_state = J * update.truth_state;
    update.prior_state = J * update.prior_state;
    update.posterior_state = J * update.posterior_state;
    update.posterior_covariance = J * update.posterior_covariance * J';
    update.gain = J * update.gain;
end
