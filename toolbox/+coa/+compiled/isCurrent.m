% Copyright (c) 2026 Andrew Binder

function current = isCurrent()
    % ISCURRENT Whether the compiled integrations match the present source.
    %   current = coa.compiled.isCurrent() is false when coa.compiled.build has
    %   not run on this machine, or when a toolbox file changed since. The files
    %   are looked at again RECHECK_SECONDS after the last look, so a session
    %   that edits code sees its own change within that time. It warns once
    %   when the answer is false, until the next build.
    RECHECK_SECONDS = 2;
    persistent checked result warned
    if ~isempty(checked) && toc(checked) < RECHECK_SECONDS
        current = result;
        return
    end

    built = coa.compiled.builtSource();
    current = ~isempty(built) && isequal(built, coa.compiled.sourceStamp());
    if ~current && isempty(warned)
        warned = true;
        warning('coa:compiled:isCurrent:NotCurrent', ...
                ['The compiled integrations are missing or older than the toolbox, ' ...
                 'so they run in MATLAB, much slower. With MATLAB Coder, run ' ...
                 '"buildtool compile".']);
    end
    checked = tic;
    result = current;
end
