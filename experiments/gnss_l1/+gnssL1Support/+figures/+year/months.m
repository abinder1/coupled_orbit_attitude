% Copyright (c) 2026 Andrew Binder

function month_info = months()
    % MONTHS Where each month of 2027 starts, and its short name.
    %   month_info = gnssL1Support.figures.year.months() gives the month
    %   ticks of the year figures.
    %
    %   Returns:
    %     month_info: struct with
    %       start_day  1-by-12 day of the year of each month's first day
    %       names      1-by-12 string, "Jan" to "Dec"
    YEAR = 2027;   % the year gnssL1Year runs
    MONTH_COUNT = 12;
    first_days = datetime(YEAR, 1:MONTH_COUNT, 1);
    month_info.start_day = day(first_days, 'dayofyear');
    month_info.names = string(first_days, 'MMM');
end
