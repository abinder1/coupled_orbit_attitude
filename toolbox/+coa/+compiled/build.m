% Copyright (c) 2026 Andrew Binder

function build()
    % BUILD Compile the integrations with MATLAB Coder.
    %   coa.compiled.build() compiles every function of coa.compiled.kernel to a MEX
    %   function in +compiled/+mex, which coa.compiled.call then runs. It needs
    %   MATLAB Coder and a C compiler and takes a few minutes; without it,
    %   everything still runs, in MATLAB. Run it again after changing toolbox
    %   code: coa.compiled.isCurrent rejects compiled code older than its source.
    folder = fullfile(fileparts(mfilename('fullpath')), '+mex');
    if ~isfolder(folder)
        mkdir(folder);
    end
    stamp = coa.compiled.sourceStamp();

    % The generated C code goes to a local folder, which is discarded.
    work = tempname;
    mkdir(work);
    start_folder = cd(work);
    cleanup = onCleanup(@() leave(start_folder, work));

    settings = coder.config('mex');
    settings.IntegrityChecks = false;
    settings.ResponsivenessChecks = false;
    settings.SaturateOnIntegerOverflow = false;
    settings.GenerateReport = false;
    % Windows refuses to replace a MEX file that this session has loaded.
    clear('mex'); %#ok<CLMEX>
    for name = coa.compiled.kernelNames()
        fprintf('Compiling %s...\n', name);
        codegen('-config', settings, char("coa.compiled.kernel." + name), ...
                '-args', coa.compiled.inputTypes(name), '-o', char(name));
        movefile(name + "." + mexext, folder, 'f');
    end
    save(fullfile(folder, ['source_', mexext, '.mat']), 'stamp');

    % Forget what this session knew of the build before.
    rehash;
    clear('coa.compiled.isCurrent', 'coa.compiled.pick');
end

function leave(start_folder, work)
    % Go back, then remove the generated code.
    cd(start_folder);
    rmdir(work, 's');
end
