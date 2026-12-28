% Copyright (c) 2026 Andrew Binder

function current = isCurrent()
    % ISCURRENT Whether the compiled integrations match the present source.
    %   current = coa.compiled.isCurrent() is false when coa.compiled.build has
    %   not run on this machine, or when a toolbox file changed since. The files
    %   are looked at again RECHECK_SECONDS after the last look, so a session
    %   that edits code sees its own change within that time. It warns of a
    %   changed file once, until the next build.
    RECHECK_SECONDS = 2;
    persistent checked result warned
    if ~isempty(checked) && toc(checked) < RECHECK_SECONDS
        current = result;
        return
    end

    current = false;
    built = coa.compiled.builtSource();
    if ~isempty(built)
        current = isequal(built, coa.compiled.sourceStamp());
        if ~current && isempty(warned)
            warned = true;
            warning('coa:compiled:isCurrent:Stale', ...
                    ['The toolbox changed since its integrations were compiled, so ' ...
                     'they run in MATLAB, much slower. Run buildtool compile.']);
        end
    end
    checked = tic;
    result = current;
end
