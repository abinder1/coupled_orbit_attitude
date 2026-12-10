% Copyright (c) 2026 Andrew Binder

function file = floquetFindEuclidean(root)
    % FLOQUETFINDEUCLIDEAN Newest saved Euclidean phase-free run, if any.
    %   file = phaseFreeSupport.floquetFindEuclidean(root) searches
    %   runs/phase_free_homotopy/*euclidean*/ under the repository root and
    %   under every sibling worktree of it (the Euclidean branch runs in its
    %   own worktree) for .mat files and returns the newest one, or '' if
    %   none exists. Used only for the comparison in the Floquet report.
    arguments
        root (1, :) char
    end
    pattern = fullfile('runs', 'phase_free_homotopy', '*euclidean*', '*.mat');
    listing = dir(fullfile(root, pattern));
    listing = [listing; dir(fullfile(fileparts(root), '*', pattern))];
    file = '';
    if isempty(listing)
        return
    end
    [~, newest] = max([listing.datenum]);
    file = fullfile(listing(newest).folder, listing(newest).name);
end
