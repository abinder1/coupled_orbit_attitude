% Copyright (c) 2026 Andrew Binder

function writePanels(panels, base_path, options)
    % WRITEPANELS Save each panel's figure as base_path_a, _b, ..., then close it.
    %   gnssL1Support.figures.writePanels(panels, base_path) saves the figure
    %   of each axes made by createPanel (.png, .pdf and .fig). The paper sets the
    %   part labels a), b), ... under each one, as AIAA asks (AIAA template
    %   v1.2, "Images, Figures and Tables"), in its own font.
    %
    %   Args:
    %     panels: axes handles from createPanel, in reading order.
    %     base_path: path and file name without extension or letter.
    %     options.AlignPlotAreas: true for panels of one width stacked on
    %       the page: every plot area gets the same left edge and width,
    %       and each file keeps its whole figure, so their x axes line up.
    arguments
        panels matlab.graphics.axis.Axes
        base_path (1, 1) string
        options.AlignPlotAreas (1, 1) logical = false
    end

    padding = "tight";
    if options.AlignPlotAreas
        alignPlotAreas(panels);
        padding = "figure";
    end
    % Writing one figure can shrink the others (write), so each gets back
    % the size it had here before it is written.
    figures = arrayfun(@(panel) ancestor(panel, 'figure'), panels);
    set(figures, 'Units', 'centimeters');
    sizes_cm = reshape([figures.Position], 4, []).';
    for k = 1:numel(panels)
        figure_handle = figures(k);
        figure_handle.Position = sizes_cm(k, :);
        letter = char('a' + k - 1);
        gnssL1Support.figures.write(figure_handle, base_path + "_" + letter, ...
                                    'Padding', padding);
        close(figure_handle);
    end
end

function alignPlotAreas(panels)
    % Gives every panel the plot area that leaves room for the widest tick
    % and axis labels of any of them: the largest left edge and the
    % smallest right edge, in centimeters.
    set(panels, 'Units', 'centimeters');
    inner_cm = reshape([panels.InnerPosition], 4, []).';
    left_cm = max(inner_cm(:, 1));
    right_cm = min(inner_cm(:, 1) + inner_cm(:, 3));
    for k = 1:numel(panels)
        panels(k).InnerPosition = [left_cm, inner_cm(k, 2), right_cm - left_cm, ...
                                   inner_cm(k, 4)];
    end
end
