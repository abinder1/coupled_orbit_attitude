% Copyright (c) 2026 Andrew Binder

function count = secondsPerMinute()
    % SECONDSPERMINUTE Seconds in one minute, for s <-> min conversions.
    %   count = coa.util.secondsPerMinute() returns 60. Solver and scenario
    %   times are in seconds while the filter and tether plots show minutes;
    %   every such conversion reads the factor from here.
    count = 60;
end
