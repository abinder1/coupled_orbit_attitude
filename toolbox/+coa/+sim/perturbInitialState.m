% Copyright (c) 2026 Andrew Binder

function state = perturbInitialState(stream, initial_state, initial_factor)
    % PERTURBINITIALSTATE Add a random initial error drawn from the filter covariance.
    %   state = coa.sim.perturbInitialState(stream, initial_state, initial_factor)
    % initial_state is 18x1 and initial_factor is the 18x18 factor A from
    % coa.sim.makeInitialEstimate, so the added error A * randn(18, 1) has
    % covariance A * A'. The draw comes from stream, a RandStream; the
    % global stream is never touched.
    arguments
        stream (1, 1) RandStream
        initial_state (18, 1) double
        initial_factor (18, 18) double
    end

    state = initial_state + initial_factor * randn(stream, coa.util.stateLength(), 1);
end
