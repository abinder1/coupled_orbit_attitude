% Copyright (c) 2026 Andrew Binder

function positions = axisPositions(epochs_et)
    % AXISPOSITIONS Where epochs fall on the year figures' time axes.
    %   positions = gnssL1Support.figures.year.axisPositions(epochs_et)
    %   places epochs on the two time axes of the year figures.
    %
    %   Args:
    %     epochs_et: epochs of any size [s, TDB past J2000].
    %
    %   Returns:
    %     positions: struct, each field the size of epochs_et:
    %       month  month - 0.5 + (days since the month began) / (days in
    %              the month): month m spans m - 0.5 to m + 0.5, centered
    %              on the tick where a month's value is drawn (coverage),
    %              so 0.5 is 1 January 00:00 and 2.0 is mid-February
    %       day    1 + days since 1 January 00:00, the axis whose ticks
    %              sit on each month's first day (finishTimeAxes)
    arguments
        epochs_et double {mustBeFinite}
    end

    % shortcut: reads TDB as UTC, 69 s apart in 2027, far below one
    % pixel of either axis; convert with cspice_et2utc if a plot ever
    % needs seconds.
    J2000 = datetime(2000, 1, 1, 12, 0, 0);
    times = J2000 + seconds(epochs_et);

    month_start = dateshift(times, 'start', 'month');
    days_in_month = day(dateshift(times, 'end', 'month'));
    positions.month = month(times) - 0.5 + days(times - month_start) ./ days_in_month;
    positions.day = 1 + days(times - dateshift(times, 'start', 'year'));
end
