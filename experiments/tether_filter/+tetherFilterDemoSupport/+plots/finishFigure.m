% Copyright (c) 2026 Andrew Binder

function finishFigure(fig, options, key)
    % FINISHFIGURE Save and close a figure as options.plot_modes.(key) says.
    %   tetherFilterDemoSupport.plots.finishFigure(fig, options, key)
    % coa.figures.finish writes it in "save" and "both" modes to
    % options.plot_output_folder, as key plus the figure name with
    % non-alphanumerics replaced by underscores, in options.plot_file_format
    % at options.plot_resolution.
    mode = options.plot_modes.(key);
    if ~coa.figures.writesFiles(mode)
        % A shown figure needs no file name, nor the output settings.
        return
    end

    stem = strip(regexprep(string(fig.Name), '[^A-Za-z0-9]+', '_'), '_');
    file = fullfile(options.plot_output_folder, ...
                    key + "_" + stem + "." + options.plot_file_format);
    coa.figures.finish(fig, mode, file, ...
                       "resolution", options.plot_resolution);
end
