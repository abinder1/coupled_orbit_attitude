% Copyright (c) 2026 Andrew Binder

% Continue the CR3BP halo to DE440 at one start epoch, the perigee. Other
% start epochs are subsampled from the saved eight-revolution baseline in
% data/ephemeris_halo/ rather than continued here one by one.
clear;
clc;
close('all');

experiment_folder = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(experiment_folder));
addpath(experiment_folder, fullfile(root, 'toolbox'), ...
        fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
options = ephemerisHaloSupport.homotopyOptions();
ephemerisHaloSupport.runWithFailureReport(options);
