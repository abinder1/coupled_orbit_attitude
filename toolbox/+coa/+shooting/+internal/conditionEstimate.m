% Copyright (c) 2026 Andrew Binder

function condition = conditionEstimate(jacobian)
    % CONDITIONESTIMATE Estimate conditioning without changing the random stream.
    state = rng;
    cleanup = onCleanup(@() rng(state));
    condition = condest(jacobian);
end
