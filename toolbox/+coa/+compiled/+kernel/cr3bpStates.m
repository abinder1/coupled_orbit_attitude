% Copyright (c) 2026 Andrew Binder

function states = cr3bpStates(times, state, mu, tolerances)
    % CR3BPSTATES CR3BP states and state transition matrices at given times.
    %   states = coa.compiled.kernel.cr3bpStates(times, state, mu, tolerances)
    % integrates coa.orbit.cr3bp and its variational equations from the 6x1
    % rotating state at times(1) and returns the 42xN [x; Phi(:)] at the 1xN
    % times. tolerances has fields relative and absolute.
    options = odeset('RelTol', tolerances.relative, 'AbsTol', tolerances.absolute);
    rhs = @(time, augmented) stateAndStmRate(augmented, mu);
    initial = [state; reshape(eye(6), [], 1)];
    states = coa.compiled.sampleToEnd(rhs, times, initial, options);
end

function derivative = stateAndStmRate(augmented, mu)
    % Rate of [x; Phi(:)].
    state = augmented(1:6);
    stm = reshape(augmented(7:42), 6, 6);
    [acceleration, da_dp, da_dv] = coa.orbit.cr3bp(state, mu);
    system_matrix = [zeros(3), eye(3); da_dp, da_dv];
    derivative = [state(4:6); acceleration; reshape(system_matrix * stm, [], 1)];
end
