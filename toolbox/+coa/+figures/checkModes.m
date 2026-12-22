% Copyright (c) 2026 Andrew Binder

function checkModes(plot_modes, expected_keys)
    % CHECKMODES Check an experiment's plot modes before it runs.
    %   coa.figures.checkModes(plot_modes, expected_keys) checks the struct
    %   plot_modes against expected_keys, the names of the experiment's plots
    %   (a string array or cell array of names, usually the fieldnames of its
    %   default options' plot_modes). It errors with
    %   coa:figures:checkModes:PlotModeKeys naming any unknown or missing key,
    %   and with coa:figures:checkModes:InvalidMode naming each plot whose
    %   value is not one of the plot modes:
    %     "off"   not drawn
    %     "show"  drawn on screen only
    %     "save"  drawn hidden, written to file, then closed
    %     "both"  drawn on screen and written to file
    %   Values may be strings or character vectors.
    arguments
        plot_modes (1, 1) struct
        expected_keys string
    end

    % Every expected plot has a mode, and no other key is set.
    names = string(fieldnames(plot_modes))';
    expected_keys = expected_keys(:)';
    unknown = setdiff(names, expected_keys);
    missing = setdiff(expected_keys, names);
    if ~isempty(unknown) || ~isempty(missing)
        error('coa:figures:checkModes:PlotModeKeys', ...
              'plot_modes has unknown keys [%s] and lacks keys [%s].', ...
              strjoin(unknown, ', '), strjoin(missing, ', '));
    end

    % Every mode is one of the four.
    modes = string(struct2cell(plot_modes))';
    invalid = ~ismember(modes, ["off", "show", "save", "both"]);
    if any(invalid)
        error('coa:figures:checkModes:InvalidMode', ...
              'Plot modes must be "off", "show", "save" or "both"; invalid: %s.', ...
              strjoin(names(invalid), ', '));
    end
end
