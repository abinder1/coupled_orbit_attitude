% Copyright (c) 2026 Andrew Binder

function write(figure_handle, base_path, options)
    % WRITE Save a figure as PNG to view, PDF to print and FIG to edit.
    %   gnssL1Support.figures.write(figure_handle, base_path) writes
    %   base_path.png (300 dpi), base_path.pdf (vector) and base_path.fig.
    %   The PNG and PDF print negative tick labels with a true minus sign,
    %   not a hyphen. The .fig keeps MATLAB's own automatic tick labels and
    %   opens visible, so a figure can be adjusted by hand while it is
    %   drafted; the script is changed to match once it is final.
    %
    %   Args:
    %     figure_handle: the figure to save.
    %     base_path: path and file name without extension.
    %     options.Padding: "tight" (default) crops the PNG and PDF to what is
    %       drawn; "figure" keeps the whole figure, so panels of one width
    %       whose plot areas were aligned stay aligned on the page.
    arguments
        figure_handle (1, 1) matlab.ui.Figure
        base_path (1, 1) string
        options.Padding (1, 1) string ...
            {mustBeMember(options.Padding, ["tight", "figure"])} = "tight"
    end

    RESOLUTION_DPI = 300;
    rulers = minusSignTicks(figure_handle);
    exportgraphics(figure_handle, base_path + ".png", 'Resolution', RESOLUTION_DPI, ...
                   'Padding', options.Padding);
    exportgraphics(figure_handle, base_path + ".pdf", 'ContentType', 'vector', ...
                   'Padding', options.Padding);
    set(rulers, 'TickLabelsMode', 'auto');
    % Saved visible and with its menus, else double-clicking the .fig
    % would open nothing, or a figure that can't be edited by hand.
    set(figure_handle, 'MenuBar', 'figure', 'ToolBar', 'auto', 'Visible', 'on');
    savefig(figure_handle, base_path + ".fig");
    figure_handle.Visible = 'off';
end

function rulers = minusSignTicks(figure_handle)
    % Swap each hyphen in the automatic tick labels of every axis for a
    % minus sign (U+2212), and return the rulers changed, whose labels
    % are frozen until set back to automatic.
    MINUS_SIGN = char(8722);
    rulers = gobjects(0);
    for panel = findall(figure_handle, 'Type', 'axes').'
        for ruler = [panel.XAxis(:); panel.YAxis(:)].'
            labels = string(ruler.TickLabels);
            if strcmp(ruler.TickLabelsMode, 'auto') && any(contains(labels, "-"))
                ruler.TickLabels = replace(labels, "-", MINUS_SIGN);
                rulers(end + 1) = ruler; %#ok<AGROW> a handful of rulers
            end
        end
    end
end
