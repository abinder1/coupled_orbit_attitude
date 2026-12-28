% Copyright (c) 2026 Andrew Binder

function stamp = builtSource()
    % BUILTSOURCE The source the compiled integrations were built from.
    %   stamp = coa.compiled.builtSource() is the coa.compiled.sourceStamp that
    %   coa.compiled.build saved, or [] when nothing was built for this kind of
    %   machine.
    stamp = [];
    path = fullfile(fileparts(mfilename('fullpath')), '+mex', ...
                    ['source_', mexext, '.mat']);
    if isfile(path)
        saved = load(path, 'stamp');
        stamp = saved.stamp;
    end
end
