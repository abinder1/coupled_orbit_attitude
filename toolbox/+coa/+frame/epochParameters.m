% Copyright (c) 2026 Andrew Binder

function at_epoch = epochParameters(parameters, time)
    % EPOCHPARAMETERS Dynamics parameters with the ephemeris evaluated once.
    %   at_epoch = coa.frame.epochParameters(parameters, time) returns prepared
    %   emframe dynamics that every function here accepts at the scalar time, so
    %   the bodies and frame terms of one rate share the ephemeris work. An
    %   ephemeris built by hand, with no series field, comes back unchanged.
    %   series wins over the ephemeris's queries, so code that replaces a query
    %   must also remove series.
    if isfield(parameters.ephemeris, 'series')
        at_epoch = emframe.parametersAtEpoch(parameters.force, ...
                                             parameters.ephemeris.series, time);
    else
        at_epoch = parameters;
    end
end
