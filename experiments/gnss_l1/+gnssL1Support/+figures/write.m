% Copyright (c) 2026 Andrew Binder

function write(figure_handle, base_path)
    % WRITE Save a figure as PNG to view, PDF to print and FIG to edit.
    %   gnssL1Support.figures.write(figure_handle, base_path) writes
    %   base_path.png (300 dpi), base_path.pdf (vector) and base_path.fig.
    %   The .fig opens visible in MATLAB, so a figure can be adjusted by hand
    %   while it is drafted; the script is changed to match once it is final.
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
    % Saved visible, else double-clicking the .fig would open nothing.
    figure_handle.Visible = 'on';
    savefig(figure_handle, base_path + ".fig");
    figure_handle.Visible = 'off';
end
