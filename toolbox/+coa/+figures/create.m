% Copyright (c) 2026 Andrew Binder

function fig = create(mode, varargin)
    % CREATE Create a figure for a plot mode, hidden when it is only saved.
    %   fig = coa.figures.create(mode, Name, Value, ...) passes the
    %   name-value arguments to figure and sets Visible: off for mode
    %   "save", so a batch run draws offscreen and skips the cost of
    %   drawing to the display; on for "show" and "both". Callers skip
    %   "off" plots before drawing them.
    arguments
        mode (1, 1) string
    end
    arguments (Repeating)
        varargin
    end

    visible = 'on';
    if mode == "save"
        visible = 'off';
    end
    fig = figure(varargin{:}, 'Visible', visible);
end
