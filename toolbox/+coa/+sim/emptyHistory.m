% Copyright (c) 2026 Andrew Binder

function history = emptyHistory()
    % EMPTYHISTORY Allocate arrays; update times appear twice for prior and posterior.
    history.time = zeros(1, 0);
    history.position_error = zeros(9, 0);
    history.velocity_error = zeros(9, 0);
    history.position_sigma = zeros(9, 0);
    history.velocity_sigma = zeros(9, 0);
end
