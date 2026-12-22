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

% The 1e-3 cost is a reported shape benchmark here, not a validation gate.
options.enforce_cost_limit = false;
% Reported, not a gate: the halo's unstable multiplier is about 267 per
% revolution, so over eight revolutions round-off grows past any useful
% threshold and one propagation cannot follow the patched arc.
options.enforce_frame_check = false;
% Saves a frame image and patch data per accepted attempt.
options.save_continuation_frames = true;

% Smaller steps than the four-revolution run's single 1.1 landing, with a
% step-control target matched to the corrector effort on this longer arc.
options.continuation.initial_step = 0.1;
options.continuation.max_step = 0.12;
options.continuation.target_iterations = 5;

% The loose 3e-5 residual tolerance of homotopyOptions, not the integration
% tolerance below, set this run's segment defect: 2.46e-7 against the 1e-7
% gate. Correct the epsilon = 1 point to below the gate; earlier points stay
% loose, for speed (results note, docs/notes/ephemeris_halo_perigee_results.md).
options.continuation.landing_tolerance = 2e-8;

options.segment.ode = odeset('RelTol', 2e-7, 'AbsTol', 2e-7);
ephemerisHaloSupport.runWithFailureReport(options);
