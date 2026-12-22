% Copyright (c) 2026 Andrew Binder

function count = secondsPerDay()
    % SECONDSPERDAY Seconds in one day, for s <-> day conversions.
    %   count = coa.util.secondsPerDay() returns 86400. Ephemeris epochs and
    %   scenario durations are in seconds while run lengths, margins and plot
    %   axes are in days; every such conversion reads the factor from here.
    count = 86400;
end
