% Copyright (c) 2026 Andrew Binder

function figure_handle = create(width_cm, height_cm, font_size)
    % CREATE An invisible white figure for a two-column journal page.
    %   figure_handle = gnssL1Support.figures.create(width_cm, height_cm,
    %   font_size) opens a hidden figure in the light theme, so batch runs
    %   draw offscreen and look the same on any MATLAB theme.
    %
    %   Args:
    %     width_cm: figure width [cm].
    %     height_cm: figure height [cm].
    %     font_size: size of every axes, text and legend font [pt].
    %
    %   Returns:
    %     figure_handle: the new figure.
    arguments
        width_cm (1, 1) double {mustBePositive}
        height_cm (1, 1) double {mustBePositive}
        font_size (1, 1) double {mustBePositive}
    end

    figure_handle = figure('Visible', 'off', 'Units', 'centimeters', ...
                           'Position', [2 2 width_cm height_cm], 'Color', 'w');
    theme(figure_handle, 'light');
    set(figure_handle, 'DefaultAxesFontSize', font_size, ...
        'DefaultTextFontSize', font_size, 'DefaultLegendFontSize', font_size);
end
