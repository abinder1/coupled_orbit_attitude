% Copyright (c) 2026 Andrew Binder

function state = perturbInitialState(initial_state, initial_factor)
    % PERTURBINITIALSTATE Add a random initial error drawn from the filter covariance.
    %   state = coa.sim.perturbInitialState(initial_state, initial_factor)
    % initial_state is 18x1 and initial_factor is the 18x18 factor A from
    % coa.sim.makeInitialEstimate, so the added error A * randn(18, 1) has
    % covariance A * A'. Uses the global random stream.
    state = initial_state + initial_factor * randn(18, 1);
end
