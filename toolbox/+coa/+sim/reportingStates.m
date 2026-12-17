% Copyright (c) 2026 Andrew Binder

function rotating = reportingStates(time, states, parameters)
    % REPORTINGSTATES Map pulsating states to fixed-scale rotating coordinates.
    %   rotating = coa.sim.reportingStates(time, states, parameters)
    % time is 1xN nondimensional scenario time, states is 18xN pulsating, and
    % parameters is coa.sim.loadEphemeris output. rotating is 18xN in the
    % fixed length and time scales of the configuration.
    %   Implements eq:pf-dimensional-reporting (docs/derivations/pulsating_filter.tex).
    arguments
        time (1, :) double {mustBeReal, mustBeFinite}
        states (18, :) double {mustBeReal, mustBeFinite}
        parameters (1, 1) struct
    end
    import coa.sim.internal.report.reportingJacobian

    if size(states, 2) ~= numel(time)
        error('coa:sim:reportingStates:SampleCount', ...
              'Each sample time must have one state.');
    end

    rotating = zeros(size(states));
    for k = 1:numel(time)
        rotating(:, k) = reportingJacobian(time(k), parameters) * ...
                         states(:, k);
    end
end
