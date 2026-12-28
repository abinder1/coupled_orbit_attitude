% Copyright (c) 2026 Andrew Binder

function stamp = sourceStamp()
    % SOURCESTAMP Name, size and time of every toolbox file, and the MATLAB release.
    %   stamp = coa.compiled.sourceStamp() covers this toolbox and emframe's, the
    %   two whose code coa.compiled.build compiles.
    here = fileparts(fileparts(mfilename('fullpath')));
    emframe = fileparts(which('emframe.makeForceModel'));
    files = [dir(fullfile(here, '**', '*.m')); dir(fullfile(emframe, '**', '*.m'))];
    stamp = struct('names', {{files.name}}, 'bytes', [files.bytes], ...
                   'times', [files.datenum], 'release', version);
end
