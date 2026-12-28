% Copyright (c) 2026 Andrew Binder

% tetherNoiseCalibration
%   Calibrate the filter's process noise: compare its free-body model with the
%   ephemeris along the default four-hour truth at five start times across half
%   a lunar month, and print the PSDs of each channel, the largest over the
%   starts, and the values coa.sim.internal.estimate.calibratedProcessNoise
%   stores. That function takes the payload and common channels from the
%   "Largest" column and a floor for the two tether channels; update it and the
%   table after eq:pf-tether-noise-floor when the filter's model or the default
%   scenario changes. Requires the local DE440 files of tetherFilterDemo.

clear;
clc;
experiment_folder = fileparts(mfilename('fullpath'));
root_folder = fullfile(experiment_folder, '..', '..');
addpath(experiment_folder);
addpath(fullfile(root_folder, 'toolbox'));
addpath(fullfile(root_folder, 'external', 'ephem_integrator', 'toolbox'));

% Days after the default start, an apogee: the Moon approaches fastest near
% day 7 and is near perigee on day 14.
start_days = [0, 3.5, 6.9, 10, 14];
channels = ["tension_psd", "transverse_psd", "body_3_acceleration_psd", ...
            "common_acceleration_psd"];

coa.compiled.requireCurrent();
data = emframe.de440.readConfigured(coa.sim.ephemerisConfigPath());
default = coa.sim.ScenarioConfig();
psd = zeros(numel(channels), numel(start_days));
for k = 1:numel(start_days)
    start_et = default.ephemeris_start_et + start_days(k) * coa.util.secondsPerDay();
    config = coa.sim.ScenarioConfig('ephemeris_start_et', start_et);
    parameters = coa.sim.prepareEphemeris(config, data);
    initial_state = coa.sim.makeInitialEstimate(config, parameters);
    scenario = coa.sim.propagateScenario(initial_state, config, parameters);

    % The filter's free-body model (coa.sim.internal.estimate.filterRate).
    model = @(time, state) ...
        coa.orbit.pulsatingEarthMoon(state, coa.frame.scales(time, parameters));
    result = tetherFilterSupport.calibrateProcessNoise(config, parameters, ...
                                                       scenario, model);
    for c = 1:numel(channels)
        psd(c, k) = result.(channels(c));
    end
end

% The stored PSDs are in solver units; the calibration is in m^2/s^3.
length_scale_m = coa.util.metersPerKilometer() * default.length_scale;
to_physical = length_scale_m^2 / default.time_scale^3;
stored = default.process_noise;

fprintf('Process-noise PSDs [m^2/s^3] by start day\n');
fprintf('%-25s', 'Channel');
fprintf(' %15s', "Day " + start_days, "Largest", "Stored");
fprintf('\n');
for c = 1:numel(channels)
    fprintf('%-25s', channels(c));
    fprintf(' %15.8g', psd(c, :), max(psd(c, :)), stored.(channels(c)) * to_physical);
    fprintf('\n');
end
