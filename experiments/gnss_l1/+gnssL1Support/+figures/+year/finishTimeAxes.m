% Copyright (c) 2026 Andrew Binder

function finishTimeAxes(panels, day_count)
    % FINISHTIMEAXES Shared day-of-year axes with month ticks, stacked panels.
    %   gnssL1Support.figures.year.finishTimeAxes(panels, day_count) links the
    %   x axes, ticks each month's first day, names the months under the
    %   bottom panel only, and labels the panels (a), (b), ...
    %
    %   Args:
    %     panels: axes handles, top to bottom.
    %     day_count: days in the year.
    arguments
        panels matlab.graphics.axis.Axes
        day_count (1, 1) double {mustBePositive, mustBeInteger}
    end

    month_info = gnssL1Support.figures.year.months();
    linkaxes(panels, 'x');
    xlim(panels(end), [1, day_count]);
    set(panels, 'XTick', month_info.start_day, 'Box', 'on', 'Layer', 'top', ...
        'TickDir', 'out', 'XGrid', 'on', 'YGrid', 'on');
    set(panels(1:end - 1), 'XTickLabel', []);
    set(panels(end), 'XTickLabel', month_info.names);
    xlabel(panels(end), '2027 (UTC)');
    gnssL1Support.figures.labelPanels(panels);
end
