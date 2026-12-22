% Copyright (c) 2026 Andrew Binder

function preparePlotOutput(options)
    % PREPAREPLOTOUTPUT Check options.plot_modes and create the output folder.
    %   tetherFilterSupport.plots.preparePlotOutput(options)
    % Fail before the long run on a mistyped plot setting; create the output
    % folder if any plot is saved.

    given = string(fieldnames(options.plot_modes))';
    unknown = setdiff(given, plotKeys());
    missing = setdiff(plotKeys(), given);
    if ~isempty(unknown) || ~isempty(missing)
        error('tetherFilterSupport:plots:preparePlotOutput:PlotModeKeys', ...
              ['options.plot_modes has unknown keys [%s] and lacks ' ...
               'keys [%s].'], ...
              strjoin(unknown, ', '), strjoin(missing, ', '));
    end

    coa.figures.checkModes(options.plot_modes);

    modes = string(struct2cell(options.plot_modes));
    if any(coa.figures.writesFiles(modes)) && ~isfolder(options.plot_output_folder)
        mkdir(options.plot_output_folder);
    end
end

function keys = plotKeys()
    % PLOTKEYS Every plot whose mode options.plot_modes sets.
    keys = ["prediction_history", "trajectory", "anees", "rmse", ...
            "innovations", ...
            "residuals", "corner", "relative_corner"];
end
