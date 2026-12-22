% Copyright (c) 2026 Andrew Binder

function config_path = ephemerisConfigPath()
    % EPHEMERISCONFIGPATH Path of this machine's local DE440 configuration file.
    %   config_path = coa.sim.ephemerisConfigPath() returns
    %   <repository root>/config/ephemeris-truth-config.json as a string, the
    %   Git-ignored copy of config/ephemeris-truth-config.example.json that
    %   names the local DE440 header and coefficient files
    %   (docs/guides/ephemeris_setup.md). Pass it to coa.sim.loadEphemeris or
    %   emframe.de440.readConfigured; the file need not exist (emframe then reads the
    %   EMFRAME_DE440_* environment variables).

    % This file is toolbox/+coa/+sim/ephemerisConfigPath.m: four levels up is
    % the repository root.
    root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
    config_path = string(fullfile(root, 'config', 'ephemeris-truth-config.json'));
end
