% Copyright (c) 2026 Andrew Binder

function finishFigure(fig, options, key)
    % FINISHFIGURE Apply the publication style, then save and close if requested.
    %   tetherQuasiHaloSupport.plots.finishFigure(fig, options, key) sets 9-point
    %   Arial text, thin recessive axes and light grids. coa.figures.finish
    %   then follows options.plot_modes.(key): in "save" and "both" modes it
    %   writes key.fig (editable) and key.png (600 dpi) to
    %   options.output_folder, and "save" closes the hidden figure.

    % Publication style: 9-point Arial, thin gray axes, a faint major grid.
    colors = tetherQuasiHaloSupport.plots.palette();
    set(findall(fig, 'Type', 'axes'), 'FontName', 'Arial', 'FontSize', 9, ...
        'LineWidth', 0.6, 'TickDir', 'out', 'Box', 'off', ...
        'XColor', colors.secondary, 'YColor', colors.secondary, ...
        'ZColor', colors.secondary, 'GridColor', colors.secondary, ...
        'GridAlpha', 0.15, 'XGrid', 'on', 'YGrid', 'on', 'ZGrid', 'on', ...
        'XMinorGrid', 'off', 'YMinorGrid', 'off', 'ZMinorGrid', 'off');
    set(findall(fig, 'Type', 'legend'), 'FontName', 'Arial', 'FontSize', 8, ...
        'Box', 'off', 'TextColor', colors.ink);
    set(findall(fig, 'Type', 'colorbar'), 'FontName', 'Arial', 'FontSize', 8, ...
        'Color', colors.secondary, 'TickDirection', 'out');
    set(findall(fig, 'Type', 'text'), 'FontName', 'Arial');

    files = fullfile(options.output_folder, key + [".fig", ".png"]);
    coa.figures.finish(fig, options.plot_modes.(key), files, "resolution", 600);
end
