% Copyright (c) 2026 Andrew Binder

function writes = writesFiles(mode)
    % WRITESFILES True for the plot modes that write the figure to file.
    %   writes = coa.figures.writesFiles(mode) is true for "save" and "both"
    %   (see coa.figures.checkModes) and false otherwise, for each mode of a
    %   string array.
    arguments
        mode string
    end

    writes = ismember(mode, ["save", "both"]);
end
