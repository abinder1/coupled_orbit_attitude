% Copyright (c) 2026 Andrew Binder

function labelPanels(panels)
    % LABELPANELS Bold (a), (b), (c), ... in the top-left corner of each panel.
    %   gnssL1Support.figures.labelPanels(panels) labels the axes in panels
    %   in their order, so a caption can name each one.
    %
    %   Args:
    %     panels: axes handles, in reading order.
    arguments
        panels matlab.graphics.axis.Axes
    end

    for k = 1:numel(panels)
        text(panels(k), 0.01, 0.97, "(" + char('a' + k - 1) + ")", ...
             'Units', 'normalized', 'FontWeight', 'bold', ...
             'VerticalAlignment', 'top');
    end
end
