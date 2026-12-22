% Copyright (c) 2026 Andrew Binder

function reportFilterRun(filter_run, config)
    % REPORTFILTERRUN Print prior and posterior errors at every measurement.
    %   tetherFilterSupport.reports.reportFilterRun(filter_run, config)
    % Error norms are over all three bodies, in km and m/s. The innovation
    % nu is reported as nu' * (S \ nu) / m, the normalized innovation squared
    % per row of the m-row measurement with S its predicted covariance: about
    % 1 for a consistent filter, whatever the rows' units (eq:nis,
    % docs/derivations/ekf_health_diagnostics.tex). nu and S are from the
    % linearization at the prior, before any iteration, so linearization error
    % raises it while the prior is far from the truth, as at the default
    % scenario's first update.
    updates = filter_run.updates;
    fprintf(['EKF demonstration: %.0f-second propagation with %d evenly ' ...
             'spaced measurement updates\n'], config.duration_s, ...
            numel(config.measurement_times));
    fprintf('Measurements: %s\n', strjoin(config.measurement_sensors, ', '));
    fprintf(['NIS / row: normalized innovation squared per measurement row, ' ...
             'expected 1;\n  linearized at the prior, so larger while the ' ...
             'prior is far from the truth\n']);
    fprintf(['Update  Time [min]        NIS / row  Pos. error [km]  ' ...
             'Vel. error [m/s]\n']);

    for k = 1:numel(updates)
        prior_error = updates(k).truth_state - updates(k).prior_state;
        posterior_error = updates(k).truth_state - updates(k).posterior_state;
        pos_rows = coa.util.positionRows();
        vel_rows = coa.util.velocityRows();
        fprintf('%6d  %10.2f  %15.3g  %14.3g -> %-8.3g  %14.3g -> %-8.3g\n', ...
                k, tetherFilterSupport.toMinutes(config.measurement_times(k), ...
                                                 config), ...
                normalizedInnovation(updates(k)), ...
                stateNorm(prior_error, pos_rows, config, ...
                          'position'), ...
                stateNorm(posterior_error, pos_rows, config, ...
                          'position'), ...
                stateNorm(prior_error, vel_rows, config, ...
                          'velocity'), ...
                stateNorm(posterior_error, vel_rows, config, ...
                          'velocity'));
    end
end

function value = normalizedInnovation(update)
    % NORMALIZEDINNOVATION NIS per measurement row (eq:nis) [-].
    innovation = update.innovation;
    value = innovation' * (update.innovation_covariance \ innovation) / ...
            numel(innovation);
end

function value = stateNorm(state_error, rows, config, quantity)
    % STATENORM Convert a state-error norm to km or m/s.
    % rows selects the components; quantity is 'position' or 'velocity'.
    value = norm(state_error(rows));

    if strcmp(quantity, 'position')
        value = value * config.length_scale;
    else
        value = value * config.length_scale / config.time_scale * ...
                coa.util.metersPerKilometer();
    end
end
