% Copyright (c) 2026 Andrew Binder

function states = keplerStates(times, state, parameters, tolerances)
    % KEPLERSTATES States of the CR3BP reference and their Kepler times.
    %   states = coa.compiled.kernel.keplerStates(times, state, parameters, ...
    %       tolerances)
    % integrates coa.shooting.referenceRate from the 7x1 state at times(1) and
    % returns the 7xN states at the 1xN times. tolerances has fields relative and
    % absolute.
    options = odeset('RelTol', tolerances.relative, 'AbsTol', tolerances.absolute);
    rhs = @(time, x) coa.shooting.referenceRate(time, x, parameters);
    states = coa.compiled.sampleToEnd(rhs, times, state, options);
end
