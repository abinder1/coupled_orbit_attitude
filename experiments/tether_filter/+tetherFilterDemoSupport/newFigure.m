% Copyright (c) 2026 Andrew Binder

function fig = newFigure(config, key, varargin)
    % NEWFIGURE Create a figure, hidden when it will only be saved. Rendering offscreen
    % avoids the cost of drawing a large figure to the display.
    import tetherFilterDemoSupport.*
    visibility = 'on';
    if plotMode(config, key) == "save"
        visibility = 'off';
    end
    fig = figure(varargin{:}, 'Visible', visibility);
end
