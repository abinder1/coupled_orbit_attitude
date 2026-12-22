% Copyright (c) 2026 Andrew Binder

function figures = newFigures(existing)
    % NEWFIGURES Figures opened since existing was captured.
    %   figures = newFigures(existing) returns every open figure not in
    %   existing, the list watchFigures returned before the test drew.
    figures = setdiff(findall(groot, 'Type', 'figure'), existing);
end
