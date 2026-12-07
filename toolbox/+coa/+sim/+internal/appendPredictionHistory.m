% Copyright (c) 2026 Andrew Binder

function history = appendPredictionHistory(history, time, packed, truth, config, ...
                                           ephemeris)
    % APPENDPREDICTIONHISTORY Append reported errors and 1-sigma bounds.
    % Errors are signed Cartesian components; sigmas are componentwise.
    %   Implements eq:pf-dimensional-reporting (docs/derivations/pulsating_filter.tex).
    arguments
        history (1, 1) struct
        time (1, :) double
        packed (342, :) double
        truth (18, :) double
        config (1, 1) coa.sim.ScenarioConfig
        ephemeris (1, 1) struct
    end
    import coa.sim.internal.reportingJacobian
    state_error = packed(1:18, :) - truth;
    variance = zeros(18, numel(time));
    for k = 1:numel(time)
        J = reportingJacobian(time(k), ephemeris);
        state_error(:, k) = J * state_error(:, k);
        [~, covariance] = coa.filter.unpackStateCovariance(packed(:, k));
        variance(:, k) = diag(J * covariance * J');
    end
    position_scale = config.length_scale;
    velocity_scale = config.length_scale / config.time_scale * 1000;
    history.time = [history.time, time];
    position_rows = coa.util.positionRows();
    velocity_rows = coa.util.velocityRows();
    position_error = state_error(position_rows, :) * position_scale;
    velocity_error = state_error(velocity_rows, :) * velocity_scale;
    history.position_error = [history.position_error, position_error];
    history.velocity_error = [history.velocity_error, velocity_error];
    position_sigma = sqrt(max(variance(position_rows, :), 0));
    velocity_sigma = sqrt(max(variance(velocity_rows, :), 0));
    history.position_sigma = [history.position_sigma, ...
                              position_sigma * position_scale];
    history.velocity_sigma = [history.velocity_sigma, ...
                              velocity_sigma * velocity_scale];
end
