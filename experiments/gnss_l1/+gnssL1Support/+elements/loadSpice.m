% Copyright (c) 2026 Andrew Binder

function kernels = loadSpice(config_path)
    % LOADSPICE Put Mice on the path and load the kernels the GNSS run needs.
    %   kernels = gnssL1Support.elements.loadSpice(config_path) reads EMFRAME_MICE_ROOT
    %   (the Mice installation folder) and EMFRAME_LSK (a leapseconds kernel,
    %   such as naif0012.tls) from the JSON file at config_path, or else from
    %   the environment variables of the same names
    %   (emframe.de440.readSettings). It adds Mice to the MATLAB path and
    %   loads the leapseconds kernel and data/gnss_l1/teme.tf, which defines
    %   the COA_TEME frame of SGP4's output.
    %
    %   kernels is an onCleanup object: the two kernels stay loaded until it
    %   is cleared or goes out of scope. Mice stays on the path.
    arguments
        config_path (1, 1) string
    end

    % Mice's functions and its MEX file live in two folders of the install.
    settings = emframe.de440.readSettings(config_path, ...
                                          ["EMFRAME_MICE_ROOT", "EMFRAME_LSK"]);
    addpath(fullfile(settings.EMFRAME_MICE_ROOT, 'src', 'mice'), ...
            fullfile(settings.EMFRAME_MICE_ROOT, 'lib'));

    % data/gnss_l1/ is two folders above this package's experiment folder,
    % which holds +gnssL1Support/+elements/.
    experiment_folder = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    root = fileparts(fileparts(experiment_folder));
    teme_kernel = fullfile(root, 'data', 'gnss_l1', 'teme.tf');

    % Load both, and unload exactly these two when the caller is done.
    paths = {settings.EMFRAME_LSK, teme_kernel};
    for k = 1:numel(paths)
        cspice_furnsh(paths{k});
    end
    kernels = onCleanup(@() cellfun(@cspice_unload, paths));
end
