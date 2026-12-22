% Copyright (c) 2026 Andrew Binder

function times = timeToStayBelow(time, sigma, limits)
    % TIMETOSTAYBELOW When a sigma history falls to each limit for good.
    %   times = kalmanBucySupport.timeToStayBelow(time, sigma, limits) returns,
    %   for each entry of limits, the first sample time from which sigma stays at
    %   or below that limit to the end of the history. NaN where the last sample
    %   is still above it. A brief dip below a limit does not count.
    %     time    1xN increasing sample times.
    %     sigma   1xN sigma history, in the unit of limits.
    %     limits  1xM limits.
    %     times   1xM, in the unit of time.
    arguments
        time (1, :) double
        sigma (1, :) double
        limits (1, :) double
    end

    times = NaN(size(limits));
    for k = 1:numel(limits)
        % ~(<=) rather than (>), so a NaN sigma counts as not settled.
        last_above = find(~(sigma <= limits(k)), 1, 'last');
        if isempty(last_above)
            times(k) = time(1);
        elseif last_above < numel(time)
            times(k) = time(last_above + 1);
        end
    end
end
