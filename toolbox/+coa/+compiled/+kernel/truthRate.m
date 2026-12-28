% Copyright (c) 2026 Andrew Binder

function derivative = truthRate(time, state, tether, parameters)
    % TRUTHRATE One rate of the three-body truth, for an integration in MATLAB.
    %   derivative = coa.compiled.kernel.truthRate(time, state, tether, ...
    %       parameters)
    % is coa.sim.internal.truth.truthRate. Compiled ode113 returns states only,
    % so the truth that callers read with deval is integrated in MATLAB with
    % this rate; where the states are enough, truthStates is far faster.
    derivative = coa.sim.internal.truth.truthRate(time, state, tether, parameters);
end
