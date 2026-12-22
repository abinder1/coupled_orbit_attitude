% Copyright (c) 2026 Andrew Binder

function history = emptyHistory()
    % EMPTYHISTORY Allocate arrays; update times appear twice for prior and posterior.
    %   history = coa.sim.internal.report.emptyHistory()
    % history is a 1x1 struct of 1x0 time and 9x0 error and sigma arrays.
    % Rows are the nine position (km) or velocity (m/s) components of bodies
    % 1-3, errors being truth - estimate; columns are added by
    % coa.sim.internal.report.appendPredictionHistory.
    history.time = zeros(1, 0);
    history.position_error = zeros(9, 0);
    history.velocity_error = zeros(9, 0);
    history.position_sigma = zeros(9, 0);
    history.velocity_sigma = zeros(9, 0);
end
