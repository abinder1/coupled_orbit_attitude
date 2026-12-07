% Copyright (c) 2026 Andrew Binder

function finishFigure(fig, options, key)
    % FINISHFIGURE Write a saved figure to file and close it; leave shown figures open.
    % key is the options.plot_modes field; the file name is key plus the
    % figure name with non-alphanumerics replaced by underscores.
    if string(options.plot_modes.(key)) ~= "save"
        return
    end

    stem = strip(regexprep(string(fig.Name), '[^A-Za-z0-9]+', '_'), '_');
    file = fullfile(options.plot_output_folder, ...
                    key + "_" + stem + "." + options.plot_file_format);
    exportgraphics(fig, file, 'Resolution', options.plot_resolution);
    close(fig);
    fprintf('  Saved %s\n', file);
end
