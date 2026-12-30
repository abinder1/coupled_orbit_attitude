% Copyright (c) 2026 Andrew Binder

function write(figure_handle, base_path)
    % WRITE Save a figure as a 300 dpi PNG to view and a vector PDF to print.
    %   gnssL1Support.figures.write(figure_handle, base_path) writes
    %   base_path.png and base_path.pdf.
    %
    %   Args:
    %     figure_handle: the figure to save.
    %     base_path: path and file name without extension.
    arguments
        figure_handle (1, 1) matlab.ui.Figure
        base_path (1, 1) string
    end

    RESOLUTION_DPI = 300;
    exportgraphics(figure_handle, base_path + ".png", 'Resolution', RESOLUTION_DPI);
    exportgraphics(figure_handle, base_path + ".pdf", 'ContentType', 'vector');
end
