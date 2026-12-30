% Copyright (c) 2026 Andrew Binder

function figure_handle = create(width_cm, height_cm, font_size)
    % CREATE An invisible white figure for a journal page.
    %   figure_handle = gnssL1Support.figures.create(width_cm, height_cm,
    %   font_size) opens a hidden figure in the light theme, so batch runs
    %   draw offscreen and look the same on any MATLAB theme. Its legends
    %   default to a plain white patch with short line samples. It has no
    %   menu bar or toolbar: linked axes (linkaxes) make a hidden figure
    %   show its toolbar after the first export, which takes about 1.3 cm
    %   off the plot (MATLAB R2026b on Windows).
    %
    %   Args:
    %     width_cm: figure width [cm].
    %     height_cm: figure height [cm].
    %     font_size: size of every axes, text and legend font [pt]; the
    %       typeface is style().font_name.
    %
    %   Returns:
    %     figure_handle: the new figure.
    arguments
        width_cm (1, 1) double {mustBePositive}
        height_cm (1, 1) double {mustBePositive}
        font_size (1, 1) double {mustBePositive}
    end

    figure_handle = figure('Visible', 'off', 'Units', 'centimeters', ...
                           'Position', [2 2 width_cm height_cm], 'Color', 'w', ...
                           'MenuBar', 'none', 'ToolBar', 'none');
    theme(figure_handle, 'light');
    font_name = gnssL1Support.figures.style().font_name;
    set(figure_handle, 'DefaultAxesFontSize', font_size, ...
        'DefaultTextFontSize', font_size, 'DefaultLegendFontSize', font_size, ...
        'DefaultAxesFontName', font_name, 'DefaultTextFontName', font_name, ...
        'DefaultLegendFontName', font_name);
    % Legends sit inside the axes on a white patch with no outline, which
    % hides the grid behind the text, and with short line samples.
    LEGEND_TOKEN_SIZE_PT = [15, 18];
    set(figure_handle, 'DefaultLegendBox', 'on', 'DefaultLegendEdgeColor', 'none', ...
        'DefaultLegendColor', 'w', 'DefaultLegendItemTokenSize', LEGEND_TOKEN_SIZE_PT);
end
