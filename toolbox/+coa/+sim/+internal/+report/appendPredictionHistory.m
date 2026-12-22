% Copyright (c) 2026 Andrew Binder

function history = appendPredictionHistory(history, time, packed, truth, config, ...
                                           parameters)
    % APPENDPREDICTIONHISTORY Append reported errors and 1-sigma bounds.
    %   history = coa.sim.internal.report.appendPredictionHistory(history, time, ...
    %       packed, truth, config, parameters)
    % packed is 342xN [x; P(:)] pulsating and truth is 18xN pulsating, at the
    % 1xN nondimensional times. Errors (truth - estimate) are signed
    % Cartesian components in km and m/s; sigmas are componentwise, in the
    % same units. Both are mapped to fixed-scale rotating coordinates first.
    %   Implements eq:pf-dimensional-reporting (docs/derivations/pulsating_filter.tex).
    arguments
        history (1, 1) struct
        time (1, :) double
        packed (342, :) double
        truth (18, :) double
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
    end
    import coa.sim.internal.report.reportingJacobian

    state_error = zeros(coa.util.stateLength(), numel(time));
    variance = zeros(size(state_error));
    for k = 1:numel(time)
        J = reportingJacobian(time(k), parameters);
        [state, covariance] = coa.filter.unpackStateCovariance(packed(:, k));
        state_error(:, k) = J * (truth(:, k) - state);
        variance(:, k) = diag(J * covariance * J');
    end

    % Nondimensional to km and m/s.
    position_scale = config.length_scale;
    velocity_scale = config.length_scale / config.time_scale * ...
                     coa.util.metersPerKilometer();
    history.time = [history.time, time];
    position_rows = coa.util.positionRows();
    velocity_rows = coa.util.velocityRows();
    position_error = state_error(position_rows, :) * position_scale;
    velocity_error = state_error(velocity_rows, :) * velocity_scale;
    history.position_error = [history.position_error, position_error];
    history.velocity_error = [history.velocity_error, velocity_error];

    % max(., 0) guards against tiny negative variances from roundoff.
    position_sigma = sqrt(max(variance(position_rows, :), 0));
    velocity_sigma = sqrt(max(variance(velocity_rows, :), 0));
    history.position_sigma = [history.position_sigma, ...
                              position_sigma * position_scale];
    history.velocity_sigma = [history.velocity_sigma, ...
                              velocity_sigma * velocity_scale];
end
