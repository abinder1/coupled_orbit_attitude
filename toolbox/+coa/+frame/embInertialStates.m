% Copyright (c) 2026 Andrew Binder

function inertial = embInertialStates(times, pulsating, parameters)
    % EMBINERTIALSTATES Convert sampled pulsating states to EMB-centered inertial.
    %   inertial = coa.frame.embInertialStates(times, pulsating, parameters)
    %   converts each column of pulsating (6-by-n [rho; v]) at the matching
    %   solver time in times (1-by-n) with emframe.orbit.pulsatingToEmbInertial,
    %   using the Moon query of parameters (coa.sim.loadEphemeris or
    %   emframe.prepareScaledDynamics output). inertial is 6-by-n
    %   [position; velocity] in the length and time units of parameters.
    arguments
        times (1, :) double
        pulsating (6, :) double
        parameters (1, 1) struct
    end

    if numel(times) ~= size(pulsating, 2)
        error('coa:frame:embInertialStates:SampleCount', ...
              'times has %d entries but pulsating has %d columns.', ...
              numel(times), size(pulsating, 2));
    end

    inertial = zeros(size(pulsating));
    convert = @emframe.orbit.pulsatingToEmbInertial;
    for k = 1:numel(times)
        inertial(:, k) = convert(pulsating(:, k), parameters.ephemeris.moon(times(k)));
    end
end
