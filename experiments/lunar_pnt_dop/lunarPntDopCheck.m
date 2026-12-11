% Copyright (c) 2026 Andrew Binder

% Snapshot DOP of a user at Earth-Moon L1 served by Moon-pointing lunar PNT
% constellations through over-the-limb (sidelobe) signals, optionally with
% Earth GPS from the opposite side. Checks the narrow-cone heuristics of
% docs/notes/kalman_bucy_lunar_pnt_followup.md (cross-track ~ 1/sin(theta),
% Moon-line with clock ~ 1/theta^2). Settings and their sources are in
% lunarPntDopSupport.dopOptions; figures, summary.csv, report.md and
% result.mat go to runs/lunar_pnt_dop/<timestamp>/.
clear;
clc;
close('all');

experiment_folder = fileparts(mfilename('fullpath'));
addpath(experiment_folder);
options = lunarPntDopSupport.dopOptions();
if ~isfolder(options.output_folder)
    mkdir(options.output_folder);
end

% Idealized cone geometries against the closed forms (seconds).
cone = options.cone_sweep;
sweep = lunarPntDopSupport.coneSweep(cone.n_sat, cone.theta_deg, cone.n_draws, ...
                                     cone.seed);

% Sampled constellations seen from L1 (about a minute for a month at 5 min).
fprintf('Sampling %d epochs...\n', ...
        floor(options.duration_s / options.sample_step_s) + 1);
result = lunarPntDopSupport.runCheck(options);

save(fullfile(options.output_folder, 'result.mat'), 'result', 'sweep', 'options');
summary = lunarPntDopSupport.writeReport(result, sweep, options);
lunarPntDopSupport.plotResults(result, sweep, options);
fprintf('Wrote %s\n', options.output_folder);
