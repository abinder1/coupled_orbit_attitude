% Copyright (c) 2026 Andrew Binder

function count = secondsPerHour()
    % SECONDSPERHOUR Seconds in one hour, for s <-> h conversions.
    %   count = coa.util.secondsPerHour() returns 3600. Scenario durations are
    %   in seconds while the spring-damper demo's runs, early window and plots
    %   are in hours; every such conversion reads the factor from here.
    count = 3600;
end
