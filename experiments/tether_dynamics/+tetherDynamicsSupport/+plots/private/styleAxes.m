% Copyright (c) 2026 Andrew Binder

function styleAxes(ax)
    % STYLEAXES Shared publication-style formatting for the halo plots.
    %   styleAxes(ax) applies the shared style to the axes ax.
    set(ax, 'FontSize', 10, 'LineWidth', 0.75, 'Box', 'on', 'TickDir', 'in', ...
        'TickLabelInterpreter', 'latex', 'Layer', 'top', ...
        'XMinorTick', 'on', 'YMinorTick', 'on', ...
        'GridAlpha', 0.15, 'MinorGridAlpha', 0.08);
    grid(ax, 'on');
end
