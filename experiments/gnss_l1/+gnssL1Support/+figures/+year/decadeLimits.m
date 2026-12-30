% Copyright (c) 2026 Andrew Binder

function limits = decadeLimits(values, headroom_decades)
    % DECADELIMITS Log-axis limits on whole decades around the data.
    %   limits = gnssL1Support.figures.year.decadeLimits(values,
    %   headroom_decades) gives the decade at or below the smallest value
    %   and the decade at or above the largest, plus headroom_decades empty
    %   decades on top for a legend, so the axis fits the data.
    %
    %   Args:
    %     values: positive numbers, any shape; NaN left out.
    %     headroom_decades: whole decades added above the data.
    %
    %   Returns:
    %     limits: [low, high], each a power of ten.
    arguments
        values double
        headroom_decades (1, 1) double {mustBeNonnegative, mustBeInteger}
    end

    known = values(~isnan(values));
    limits = 10.^[floor(log10(min(known))), ...
                  ceil(log10(max(known))) + headroom_decades];
end
