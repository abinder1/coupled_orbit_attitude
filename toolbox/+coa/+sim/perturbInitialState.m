% Copyright (c) 2026 Andrew Binder

function state = perturbInitialState(initial_state, initial_factor)
    % PERTURBINITIALSTATE Add a random initial error drawn from the filter covariance.
    state = initial_state + initial_factor * randn(18, 1);
end
