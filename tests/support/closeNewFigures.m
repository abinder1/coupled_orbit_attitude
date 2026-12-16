% Copyright (c) 2026 Andrew Binder

function closeNewFigures(existing)
    % CLOSENEWFIGURES Close the figures opened since existing was captured.
    %   closeNewFigures(existing) closes every figure not in existing, the
    %   findall(groot, 'Type', 'figure') result taken before a test drew.
    close(setdiff(findall(groot, 'Type', 'figure'), existing));
end
