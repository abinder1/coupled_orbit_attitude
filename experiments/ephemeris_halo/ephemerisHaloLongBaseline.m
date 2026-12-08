% Copyright (c) 2026 Andrew Binder

% Single perigee: eight retained revolutions and two of padding on each side.
clear;
clc;
close('all');

experiment_folder = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(experiment_folder));
addpath(experiment_folder, fullfile(root, 'toolbox'), ...
        fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
options = ephemerisHaloSupport.homotopyOptions();
options.revolutions = 12;
options.padding_before = 2;
options.retained_revolutions = 8;
ephemerisHaloSupport.runExperiment(options);
