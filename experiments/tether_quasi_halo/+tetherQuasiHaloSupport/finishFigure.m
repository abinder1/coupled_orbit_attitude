% Copyright (c) 2026 Andrew Binder

function finishFigure(fig, options, key)
    % FINISHFIGURE Apply the publication style, then save and close if requested.
    %   tetherQuasiHaloSupport.finishFigure(fig, options, key) sets 9-point
    %   Arial text, thin recessive axes and light grids. In "save" and
    %   "both" modes it writes key.fig (editable) and key.png (600 dpi) to
    %   options.output_folder; "save" then closes the hidden figure, while
    %   "show" and "both" leave it on screen.

    % Publication style: 9-point Arial, thin gray axes, a faint major grid.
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

    % Only "save" and "both" write files.
    mode = string(options.plot_modes.(key));
    if ~ismember(mode, ["save", "both"])
        return
    end

    % A figure drawn hidden ("save") would also reopen hidden from its .fig;
    % this callback shows it whenever the file is opened.
    fig.CreateFcn = 'set(gcbo, ''Visible'', ''on'')';
    savefig(fig, fullfile(options.output_folder, [key, '.fig']));
    exportgraphics(fig, fullfile(options.output_folder, [key, '.png']), ...
                   'Resolution', 600);

    % A "save" figure is hidden; close it once written.
    if mode == "save"
        close(fig);
    end
end
