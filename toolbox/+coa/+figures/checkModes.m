% Copyright (c) 2026 Andrew Binder

function checkModes(plot_modes)
    % CHECKMODES Check every plot mode of an experiment before it runs.
    %   coa.figures.checkModes(plot_modes) errors with
    %   coa:figures:checkModes:InvalidMode naming each field of the struct
    %   plot_modes whose value is not one of the plot modes:
    %     "off"   not drawn
    %     "show"  drawn on screen only
    %     "save"  drawn hidden, written to file, then closed
    %     "both"  drawn on screen and written to file
    %   Values may be strings or character vectors.
    arguments
        plot_modes (1, 1) struct
    end

    names = string(fieldnames(plot_modes))';
    modes = string(struct2cell(plot_modes))';
    invalid = ~ismember(modes, ["off", "show", "save", "both"]);
    if any(invalid)
        error('coa:figures:checkModes:InvalidMode', ...
              'Plot modes must be "off", "show", "save" or "both"; invalid: %s.', ...
              strjoin(names(invalid), ', '));
    end
end
