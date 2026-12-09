% Copyright (c) 2026 Andrew Binder

% Spinning tether started on the DE440 quasi-halo (data/ephemeris_halo/):
% choose the start epoch and spin phase in options, then compare the center
% of mass with the quasi-halo. Figures and result.mat go to runs/.
clear;
clc;
close('all');

experiment_folder = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(experiment_folder));
addpath(experiment_folder, fullfile(root, 'toolbox'), ...
        fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
options = tetherQuasiHaloSupport.demoOptions();
result = tetherQuasiHaloSupport.runDemo(options);
