% Copyright (c) 2026 Andrew Binder

% tetherFilterComparison
%   Compare pulsating and fixed-scale CR3BP filters against ephemeris truth,
%   and a matched CR3BP truth/filter control. Uses the demo's four-hour
%   configuration, 100 paired trials, and the same calibrated physical noise.
%   Requires the same local DE440 configuration as tetherFilterDemo.
%   Results, including per-run per-update NEES, are saved in runs/.
%   The CR3BP control shares the initial inertial state but need not rendezvous.
%   Truth is deterministic: the assumed process noise is not sampled in truth.

clear;
clc;
example_folder = fileparts(mfilename('fullpath'));
addpath(example_folder);
addpath(fullfile(example_folder, '..', 'toolbox'));
addpath(fullfile(example_folder, '..', 'external', 'ephem_integrator', 'toolbox'));
import tetherFilterDemoSupport.*

config = demoConfig();
local_config = fullfile(example_folder, 'ephemeris-truth-config.json');
config.ephemeris_parameters = Ephemeris.loadParameters(config, local_config);
comparison = compareFilters(config, 1);

for c = 1:numel(comparison.cases)
    result = comparison.cases(c).result;
    fprintf('\n%s: per-update NEES/ANEES (%d runs)\n', ...
            comparison.cases(c).label, result.run_count);
    for b = 1:numel(result.blocks)
        fprintf('%s: %.0f%% mean bounds [%.4g, %.4g]\n', ...
                result.blocks(b).name, 100 * config.nees_confidence, ...
                result.bounds.lower(b), result.bounds.upper(b));
        for k = 1:numel(result.time_minutes)
            samples = result.nees(:, k, b);
            fprintf('  t = %7.1f min: ANEES = %.6g, NEES range [%.6g, %.6g]\n', ...
                    result.time_minutes(k), result.anees(k, b), ...
                    min(samples), max(samples));
        end
    end
end

acceleration = comparison.acceleration;
delta = acceleration.ephemeris_free - acceleration.cr3bp_free;
fprintf('\nFree-body acceleration mismatch, ephemeris minus pulsating CR3BP [m/s^2]\n');
for k = 1:numel(acceleration.labels)
    magnitude = vecnorm(reshape(delta(:, k, :), 3, []));
    rms_value = sqrt(trapz(acceleration.time_seconds, magnitude.^2) / ...
                     comparison.duration_s);
    fprintf('  %-25s RMS %.6g, peak %.6g\n', acceleration.labels(k), ...
            rms_value, max(magnitude));
end

output_folder = fullfile(example_folder, '..', 'runs', 'tetherFilterComparison');
if ~isfolder(output_folder)
    mkdir(output_folder);
end
output_file = fullfile(output_folder, 'comparison.mat');
save(output_file, 'comparison');
fprintf('\nSaved comparison results to %s\n', output_file);
