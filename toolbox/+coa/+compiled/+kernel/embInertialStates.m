% Copyright (c) 2026 Andrew Binder

function inertial = embInertialStates(times, pulsating, parameters)
    % EMBINERTIALSTATES The conversion of coa.frame.embInertialStates.
    %   inertial = coa.compiled.kernel.embInertialStates(times, pulsating, ...
    %       parameters) converts each column of the 6xN pulsating states at the
    %   matching solver time of the 1xN times. inertial is 6xN.
    inertial = zeros(size(pulsating));
    for k = 1:numel(times)
        at_epoch = coa.frame.epochParameters(parameters, times(k));
        moon = at_epoch.ephemeris.moon(times(k));
        inertial(:, k) = emframe.orbit.pulsatingToEmbInertial(pulsating(:, k), moon);
    end
end
