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
options.enforce_cost_limit = false;
options.save_continuation_frames = true;
options.continuation.initial_step = 0.1;
options.continuation.max_step = 0.12;
options.continuation.target_iterations = 5;
options.segment.ode = odeset('RelTol', 2e-7, 'AbsTol', 2e-7);
ephemerisHaloSupport.runExperiment(options);
