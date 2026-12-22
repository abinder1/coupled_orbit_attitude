% Copyright (c) 2026 Andrew Binder

function fig = newFigure(options, key, size_in)
    % NEWFIGURE Create a print-sized figure, hidden when it will only be saved.
    %   fig = tetherQuasiHaloSupport.plots.newFigure(options, key, size_in) sizes
    %   the figure to size_in = [width, height] inches, so fonts print at
    %   their nominal size. key is the options.plot_modes field, whose mode
    %   coa.figures.create follows.
    fig = coa.figures.create(options.plot_modes.(key), 'Units', 'inches', ...
                             'Position', [1, 1, size_in], 'Color', 'w');
end
