% Copyright (c) 2026 Andrew Binder

function finishFigure(fig, options, key)
    % FINISHFIGURE Apply the publication style, then save and close if requested.
    %   tetherQuasiHaloSupport.finishFigure(fig, options, key) sets 9-point
    %   Arial text, thin recessive axes and light grids. In "save" and
    %   "both" modes it writes key.pdf (vector) and key.png (600 dpi) to
    %   options.output_folder; "save" then closes the hidden figure, while
    %   "show" and "both" leave it on screen.
    colors = tetherQuasiHaloSupport.palette();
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
    mode = string(options.plot_modes.(key));
    if ~ismember(mode, ["save", "both"])
        return
    end

    % MATLAB warns on vector export of any 3-D view because it cannot
    % promise correct depth order. These 3-D panels hold only lines and
    % markers, with no surfaces or transparency, so the painters order is
    % correct; silence that one warning for this export only.
    state = warning('off', 'MATLAB:print:ContentTypeImageSuggested');
    restore = onCleanup(@() warning(state));
    exportgraphics(fig, fullfile(options.output_folder, [key, '.pdf']), ...
                   'ContentType', 'vector');
    delete(restore);
    exportgraphics(fig, fullfile(options.output_folder, [key, '.png']), ...
                   'Resolution', 600);
    if mode == "save"
        close(fig);
    end
end
