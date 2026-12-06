% Copyright (c) 2026 Andrew Binder

function rotating = reportingStates(time, states, config)
    % REPORTINGSTATES Map pulsating states to fixed-scale rotating coordinates.
    %   Implements eq:pf-dimensional-reporting (docs/derivations/pulsating_filter.tex).
    arguments
        time (1, :) double {mustBeReal, mustBeFinite}
        states (18, :) double {mustBeReal, mustBeFinite}
        config (1, 1) coa.sim.ScenarioConfig
    end
    import coa.sim.*
    import coa.sim.internal.*
    if size(states, 2) ~= numel(time)
        error('coa:sim:reportingStates:SampleCount', ...
              'Each sample time must have one state.');
    end
    rotating = zeros(size(states));
    for k = 1:numel(time)
        rotating(:, k) = reportingJacobian(time(k), config) * ...
                         states(:, k);
    end
end
