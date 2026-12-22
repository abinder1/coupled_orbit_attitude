% Copyright (c) 2026 Andrew Binder

function file = saveFigure(fig, options, name)
    % SAVEFIGURE Style a figure, write it as a 300-dpi PNG and .fig, close it.
    %   file = kalmanBucySupport.plots.saveFigure(fig, options, name) applies
    %   coa.figures.finish: the shared style (light theme, whatever theme
    %   MATLAB itself uses), then name.png and name.fig in
    %   options.output_folder. Returns the PNG path.
    settings = struct('plot_modes', struct('figure', "save"), ...
                      'plot_formats', ["png", "fig"], 'plot_resolution', 300, ...
                      'output_folder', options.output_folder);
    coa.figures.finish(fig, settings, 'figure', "name", name);
    file = string(fullfile(options.output_folder, name + ".png"));
end
