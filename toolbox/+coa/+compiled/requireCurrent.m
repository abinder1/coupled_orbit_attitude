% Copyright (c) 2026 Andrew Binder

function requireCurrent()
    % REQUIRECURRENT Stop a long run that would run uncompiled by oversight.
    %   coa.compiled.requireCurrent() errors when the compiled integrations are
    %   missing or older than the toolbox and MATLAB Coder is here to build them.
    %   Long scripts call it first. Without MATLAB Coder, or when the
    %   environment variable COA_ALLOW_UNCOMPILED is 1, the run goes on in MATLAB.
    if coa.compiled.isCurrent() || strcmp(getenv('COA_ALLOW_UNCOMPILED'), '1')
        return
    end
    if ~license('test', 'MATLAB_Coder') || isempty(which('codegen'))
        return
    end
    error('coa:compiled:requireCurrent:NotCurrent', ...
          ['The compiled integrations are missing or older than the toolbox, and ' ...
           'this run is many times slower without them. Run "buildtool compile" ' ...
           'in the repository''s folder (about 4 minutes), then start again. To ' ...
           'run in MATLAB anyway: setenv(''COA_ALLOW_UNCOMPILED'', ''1'').']);
end
