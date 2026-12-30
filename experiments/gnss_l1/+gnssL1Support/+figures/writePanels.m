% Copyright (c) 2026 Andrew Binder

function writePanels(panels, base_path)
    % WRITEPANELS Save each panel's figure as base_path_a, _b, ..., then close it.
    %   gnssL1Support.figures.writePanels(panels, base_path) saves the figure
    %   of each axes made by createPanel (.png, .pdf and .fig). The paper sets the
    %   part labels a), b), ... under each one, as AIAA asks (AIAA template
    %   v1.2, "Images, Figures and Tables"), in its own font.
    %
    %   Args:
    %     panels: axes handles from createPanel, in reading order.
    %     base_path: path and file name without extension or letter.
    arguments
        panels matlab.graphics.axis.Axes
        base_path (1, 1) string
    end

    for k = 1:numel(panels)
        figure_handle = ancestor(panels(k), 'figure');
        gnssL1Support.figures.write(figure_handle, base_path + "_" + char('a' + k - 1));
        close(figure_handle);
    end
end
