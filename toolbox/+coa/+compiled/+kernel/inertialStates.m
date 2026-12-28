% Copyright (c) 2026 Andrew Binder

function states = inertialStates(times, state, parameters, tolerances)
    % INERTIALSTATES States of a free body relative to the EMB in J2000 axes.
    %   states = coa.compiled.kernel.inertialStates(times, state, parameters, ...
    %       tolerances)
    % integrates emframe.dynamics.embInertial from the 6x1 state at times(1) and
    % returns the 6xN states at the 1xN times. tolerances has fields relative
    % and absolute.
    options = odeset('RelTol', tolerances.relative, 'AbsTol', tolerances.absolute);
    rhs = @(time, x) inertialRate(time, x, parameters);
    states = coa.compiled.sampleToEnd(rhs, times, state, options);
end

function derivative = inertialRate(time, state, parameters)
    % One rate, with the ephemeris evaluated once.
    at_epoch = coa.frame.epochParameters(parameters, time);
    derivative = emframe.dynamics.embInertial(time, state, at_epoch);
end
