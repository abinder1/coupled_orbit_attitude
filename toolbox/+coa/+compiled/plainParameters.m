% Copyright (c) 2026 Andrew Binder

function plain = plainParameters(parameters)
    % PLAINPARAMETERS Prepared dynamics without their function handles.
    %   plain = coa.compiled.plainParameters(parameters) keeps the force model and
    %   the ephemeris series of emframe.prepareScaledDynamics output: all a
    %   compiled integration can take, and all coa.frame.epochParameters needs.
    plain = struct('force', parameters.force, ...
                   'ephemeris', struct('series', parameters.ephemeris.series));
end
