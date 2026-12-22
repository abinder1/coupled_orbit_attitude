% Copyright (c) 2026 Andrew Binder

function finishFigure(fig, options, key)
    % FINISHFIGURE Style, save and close a figure as options.plot_modes.(key) says.
    %   tetherFilterSupport.plots.finishFigure(fig, options, key)
    % coa.figures.finish names the files key plus the figure name with
    % non-alphanumerics replaced by underscores, as one key may draw several
    % figures (one per measurement group, say).
    stem = strip(regexprep(string(fig.Name), '[^A-Za-z0-9]+', '_'), '_');
    coa.figures.finish(fig, options, key, "name", key + "_" + stem);
end
