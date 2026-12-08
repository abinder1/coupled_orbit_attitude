% Copyright (c) 2026 Andrew Binder

% Perigee-only Step 10; the eight-epoch sweep is deferred to Step 12.
clear;
clc;
close('all');

experiment_folder = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(experiment_folder));
addpath(experiment_folder, fullfile(root, 'toolbox'), ...
        fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
options = ephemerisHaloSupport.homotopyOptions();
ephemerisHaloSupport.runExperiment(options);
