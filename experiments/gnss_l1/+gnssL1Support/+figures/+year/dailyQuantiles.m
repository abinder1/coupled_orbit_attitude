% Copyright (c) 2026 Andrew Binder

function band = dailyQuantiles(values, day_of_year, levels)
    % DAILYQUANTILES Quantiles of each day's values, NaN left out.
    %   band = gnssL1Support.figures.year.dailyQuantiles(values, day_of_year,
    %   levels) summarizes a year of 5-minute samples day by day, because a
    %   year of samples drawn one by one is a solid block.
    %
    %   Args:
    %     values: 1-by-T samples, NaN where there is none.
    %     day_of_year: 1-by-T day of each sample, 1 to the last day.
    %     levels: quantile levels in [0, 1], e.g. [0, 0.5, 1].
    %
    %   Returns:
    %     band: numel(levels)-by-days quantiles, NaN on a day with no value.
    arguments
        values (1, :) double
        day_of_year (1, :) double {mustBePositive, mustBeInteger}
        levels (1, :) double {mustBeInRange(levels, 0, 1)}
    end

    day_count = max(day_of_year);
    band = nan(numel(levels), day_count);
    for d = 1:day_count
        today = values(day_of_year == d);
        today = today(~isnan(today));
        if ~isempty(today)
            band(:, d) = quantile(today, levels);
        end
    end
end
