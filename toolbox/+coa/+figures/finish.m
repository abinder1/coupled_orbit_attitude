% Copyright (c) 2026 Andrew Binder

function finish(fig, options, key, finish_options)
    % FINISH Style a finished figure, then write and close it as its mode says.
    %   coa.figures.finish(fig, options, key) applies coa.figures.style and
    %   then follows options.plot_modes.(key) (coa.figures.checkModes): in
    %   "save" and "both" modes it writes the figure to options.output_folder
    %   (created if missing) as key.<format> for each format, printing each
    %   path, and "save" then closes the hidden figure. "show" leaves the
    %   figure on screen and writes nothing.
    %   coa.figures.finish(..., "name", stem) names the files stem.<format>
    %   instead, for an experiment that draws several figures under one key.
    %
    %   Formats and raster resolution default to png at 150 dpi; an
    %   experiment overrides them with the optional fields
    %   options.plot_formats (string array, e.g. ["fig", "png", "pdf"]) and
    %   options.plot_resolution [dots per inch]. fig is an editable MATLAB
    %   figure, pdf a vector PDF, and any other format a raster image.
    %   Errors on an unknown mode, and on empty plot_formats in a mode that
    %   writes files.
    arguments
        fig (1, 1) matlab.ui.Figure
        options (1, 1) struct
        key {mustBeTextScalar}
        finish_options.name (1, 1) string = string(key)
    end

    % An unknown mode would write nothing.
    mode = string(options.plot_modes.(key));
    coa.figures.checkModes(struct(char(key), mode), key);

    % One style for every experiment figure, shown or saved.
    coa.figures.style(fig);
    if ~coa.figures.writesFiles(mode)
        return
    end

    % Each experiment may override the default formats and resolution.
    formats = "png";
    if isfield(options, 'plot_formats')
        formats = string(options.plot_formats);
    end
    if isempty(formats)
        error('coa:figures:finish:NoFormats', ...
              'plot_formats is empty, but mode "%s" writes files.', mode);
    end
    resolution = 150;  % dots per inch
    if isfield(options, 'plot_resolution')
        resolution = options.plot_resolution;
    end

    if ~isfolder(options.output_folder)
        mkdir(options.output_folder);
    end
    for format = formats
        file = fullfile(options.output_folder, finish_options.name + "." + format);
        writeFile(fig, file, format, resolution);
        fprintf('  Saved %s\n', file);
    end

    % A "save" figure is hidden; close it once written.
    if mode == "save"
        close(fig);
    end
end

function writeFile(fig, file, format, resolution)
    % WRITEFILE Write fig to file in format; resolution [dpi] for raster images.
    switch lower(format)
        case "fig"
            % A figure drawn hidden would also reopen hidden from its
            % .fig; this callback shows it whenever the file is opened.
            fig.CreateFcn = 'set(gcbo, ''Visible'', ''on'')';
            savefig(fig, file);
        case "pdf"
            exportgraphics(fig, file, 'ContentType', 'vector');
        otherwise
            exportgraphics(fig, file, 'Resolution', resolution);
    end
end
