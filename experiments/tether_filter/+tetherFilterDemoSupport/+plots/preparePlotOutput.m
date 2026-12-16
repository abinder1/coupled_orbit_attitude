% Copyright (c) 2026 Andrew Binder

function preparePlotOutput(options)
    % PREPAREPLOTOUTPUT Check options.plot_modes and create the output folder.
    % Fail before the long run on a mistyped plot setting; create the output
    % folder if any plot is saved.

    given = string(fieldnames(options.plot_modes))';
    unknown = setdiff(given, plotKeys());
    missing = setdiff(plotKeys(), given);
    if ~isempty(unknown) || ~isempty(missing)
        error('tetherFilterDemo:PlotModeKeys', ...
              ['options.plot_modes has unknown keys [%s] and lacks ' ...
               'keys [%s].'], ...
              strjoin(unknown, ', '), strjoin(missing, ', '));
    end

    modes = string(struct2cell(options.plot_modes));
    invalid = ~ismember(modes, ["off", "save", "show"]);
    if any(invalid)
        error('tetherFilterDemo:PlotModeValue', ...
              'Plot modes must be "off", "save", or "show"; invalid: %s.', ...
              strjoin(given(invalid'), ', '));
    end

    if any(modes == "save") && ~isfolder(options.plot_output_folder)
        mkdir(options.plot_output_folder);
    end
end

function keys = plotKeys()
    % PLOTKEYS Every plot that can be switched between "off", "save", and "show".
    keys = ["prediction_history", "trajectory", "anees", "rmse", ...
            "innovations", ...
            "residuals", "corner", "relative_corner"];
end
