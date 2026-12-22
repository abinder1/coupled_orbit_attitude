% Copyright (c) 2026 Andrew Binder

function style(fig)
    % STYLE Apply the shared publication style to every axes of a figure.
    %   coa.figures.style(fig) sets the light theme, 9-point Arial text, thin
    %   gray axes with outward ticks, a faint major grid, and borderless
    %   8-point legends and colorbars, in the coa.figures.palette ink and
    %   secondary grays.
    %   coa.figures.finish applies it to every experiment figure.
    arguments
        fig (1, 1) matlab.ui.Figure
    end

    % Light figures everywhere: the ink and grays below assume a white
    % background, and MATLAB R2025a and later may draw in a dark theme.
    if isprop(fig, 'Theme')
        theme(fig, 'light');
    end

    % Axes: 9-point Arial, thin gray axes, a faint major grid.
    colors = coa.figures.palette();
    set(findall(fig, 'Type', 'axes'), 'FontName', 'Arial', 'FontSize', 9, ...
        'LineWidth', 0.6, 'TickDir', 'out', 'Box', 'off', ...
        'XColor', colors.secondary, 'YColor', colors.secondary, ...
        'ZColor', colors.secondary, 'GridColor', colors.secondary, ...
        'GridAlpha', 0.15, 'XGrid', 'on', 'YGrid', 'on', 'ZGrid', 'on', ...
        'XMinorGrid', 'off', 'YMinorGrid', 'off', 'ZMinorGrid', 'off');

    % Legends, colorbars and free text in the same type.
    set(findall(fig, 'Type', 'legend'), 'FontName', 'Arial', 'FontSize', 8, ...
        'Box', 'off', 'TextColor', colors.ink);
    set(findall(fig, 'Type', 'colorbar'), 'FontName', 'Arial', 'FontSize', 8, ...
        'Color', colors.secondary, 'TickDirection', 'out');
    set(findall(fig, 'Type', 'text'), 'FontName', 'Arial');
end
