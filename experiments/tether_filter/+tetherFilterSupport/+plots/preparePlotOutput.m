% Copyright (c) 2026 Andrew Binder

function preparePlotOutput(options)
    % PREPAREPLOTOUTPUT Check options.plot_modes and create the output folder.
    %   tetherFilterSupport.plots.preparePlotOutput(options)
    % Fail before the long run on a mistyped plot setting (against the plots
    % demoOptions names); create the output folder if any plot is saved.
    expected_keys = fieldnames(tetherFilterSupport.demoOptions().plot_modes);
    coa.figures.checkModes(options.plot_modes, expected_keys);

    modes = string(struct2cell(options.plot_modes));
    if any(coa.figures.writesFiles(modes)) && ~isfolder(options.plot_output_folder)
        mkdir(options.plot_output_folder);
    end
end
