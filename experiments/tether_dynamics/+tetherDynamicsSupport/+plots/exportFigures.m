% Copyright (c) 2026 Andrew Binder

function exportFigures(figs, out_dir, names)
    % EXPORTFIGURES Save each figure as a vector PDF.
    %   tetherDynamicsSupport.plots.exportFigures(figs, out_dir, names) writes
    %   figs(k) to out_dir/names(k).pdf, creating out_dir if needed.
    if ~isfolder(out_dir)
        mkdir(out_dir);
    end

    for k = 1:numel(figs)
        exportgraphics(figs(k), fullfile(out_dir, names(k) + ".pdf"), ...
                       'ContentType', 'vector');
    end
end
