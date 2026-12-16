% Copyright (c) 2026 Andrew Binder

function fig = newFigure(options, key, varargin)
    % NEWFIGURE Create a figure, hidden when it will only be saved. Rendering offscreen
    % avoids the cost of drawing a large figure to the display. varargin is
    % passed to figure; key is the options.plot_modes field.
    visibility = 'on';
    if string(options.plot_modes.(key)) == "save"
        visibility = 'off';
    end
    fig = figure(varargin{:}, 'Visible', visibility);
end
