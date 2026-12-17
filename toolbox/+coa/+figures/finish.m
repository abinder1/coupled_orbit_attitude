% Copyright (c) 2026 Andrew Binder

function finish(fig, mode, files, options)
    % FINISH Write a finished figure to its files and close it, as its mode says.
    %   coa.figures.finish(fig, mode, files) writes fig to every path in the
    %   string array files when mode is "save" or "both" (coa.figures.writesFiles),
    %   printing each path, and then closes the hidden figure of a "save".
    %   "show" leaves the figure on screen and writes nothing. The extension
    %   picks the format: .fig is an editable MATLAB figure, .pdf a vector
    %   PDF, and any other extension a raster image.
    %   coa.figures.finish(..., "resolution", dpi) sets the raster
    %   resolution [dots per inch], 150 by default.
    arguments
        fig (1, 1) matlab.ui.Figure
        mode {mustBeTextScalar}
        files (1, :) string
        options.resolution (1, 1) double {mustBePositive} = 150
    end

    if ~coa.figures.writesFiles(mode)
        return
    end

    for file = files
        [~, ~, extension] = fileparts(file);
        switch lower(extension)
            case ".fig"
                % A figure drawn hidden would also reopen hidden from its
                % .fig; this callback shows it whenever the file is opened.
                fig.CreateFcn = 'set(gcbo, ''Visible'', ''on'')';
                savefig(fig, file);
            case ".pdf"
                exportgraphics(fig, file, 'ContentType', 'vector');
            otherwise
                exportgraphics(fig, file, 'Resolution', options.resolution);
        end
        fprintf('  Saved %s\n', file);
    end

    % A "save" figure is hidden; close it once written.
    if string(mode) == "save"
        close(fig);
    end
end
