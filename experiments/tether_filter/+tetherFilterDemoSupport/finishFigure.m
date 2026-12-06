% Copyright (c) 2026 Andrew Binder

function finishFigure(fig, config, key)
    % FINISHFIGURE Write a saved figure to file and close it; leave shown figures open.
    import tetherFilterDemoSupport.*
    if plotMode(config, key) ~= "save"
        return
    end
    stem = strip(regexprep(string(fig.Name), '[^A-Za-z0-9]+', '_'), '_');
    file = fullfile(config.plot_output_folder, ...
                    key + "_" + stem + "." + config.plot_file_format);
    exportgraphics(fig, file, 'Resolution', config.plot_resolution);
    close(fig);
    fprintf('  Saved %s\n', file);
end
