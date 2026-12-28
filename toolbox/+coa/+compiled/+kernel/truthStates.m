% Copyright (c) 2026 Andrew Binder

function states = truthStates(times, state, tether, parameters, tolerances)
    % TRUTHSTATES Truth states of the three bodies at given times.
    %   states = coa.compiled.kernel.truthStates(times, state, tether, ...
    %       parameters, tolerances)
    % integrates coa.sim.internal.truth.truthRate from the 18x1 state at times(1)
    % and returns the 18xN states at the 1xN times. tether is
    % coa.sim.internal.truth.tetherModel output; tolerances has fields relative
    % and absolute.
    options = odeset('RelTol', tolerances.relative, 'AbsTol', tolerances.absolute);
    rhs = @(time, x) coa.sim.internal.truth.truthRate(time, x, tether, parameters);
    states = coa.compiled.sampleToEnd(rhs, times, state, options);
end
