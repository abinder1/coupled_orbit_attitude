% Copyright (c) 2026 Andrew Binder

function states = pulsatingStates(times, state, parameters, tolerances)
    % PULSATINGSTATES States of a free body in pulsating coordinates.
    %   states = coa.compiled.kernel.pulsatingStates(times, state, parameters, ...
    %       tolerances)
    % integrates emframe.dynamics.pulsatingRotating from the 6x1 state at
    % times(1) and returns the 6xN states at the 1xN times. It shares no code
    % with coa.shooting, so it can check that package's results. tolerances has
    % fields relative and absolute.
    options = odeset('RelTol', tolerances.relative, 'AbsTol', tolerances.absolute);
    rhs = @(time, x) pulsatingRate(time, x, parameters);
    states = coa.compiled.sampleToEnd(rhs, times, state, options);
end

function derivative = pulsatingRate(time, state, parameters)
    % One rate, with the ephemeris evaluated once.
    at_epoch = coa.frame.epochParameters(parameters, time);
    derivative = emframe.dynamics.pulsatingRotating(time, state, at_epoch);
end
