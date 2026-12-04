% Copyright (c) 2026 Andrew Binder

% tetherFilterDemo
%   Demonstrates a continuous-prediction, discrete-update EKF for a tethered
%   three-body system, with evenly spaced measurement updates using all
%   implemented measurement groups. The last update occurs a configurable
%   margin before the end of the scenario (the payload rendezvous).
%
%   State ordering: x = [p1; p2; p3; v1; v2; v3], each block 3x1.
%     Body 1 = counterweight, 2 = catch mechanism, 3 = payload.
%   Ephemeris truth and the CR3BP filter default to pulsating rotating
%   coordinates; u = d(rho)/d(lambda), with Kepler-scaled lambda. Set
%   config.ephemeris_frame to "fixed" for the previous fixed-scale comparison.
%   With CR3BP truth, both use fixed-scale CR3BP axes.
%   Ephemeris truth uses all 11 supported attractors and solar 1PN over the
%   configured window starting at ET 850243598.7593319 s. It requires local
%   DE440 files configured as described in the repository README. Set
%   config.truth_model in tetherFilterDemoSupport.scenarioConfig to "cr3bp"
%   to use the CR3BP truth model instead.
%   The 55-minute inertial tether spin is an initial condition, corrected for
%   the frame rate at the initial epoch, not a prescribed spin history.
%   The tether truth and EKF use the critically damped spring-damper model;
%   process noise is included in covariance propagation, but not simulated as
%   a random realization in the truth trajectory. Measurement updates use an
%   iterated EKF (config.ekf_iterations) because the long-baseline crosslink
%   measurements are strongly nonlinear over the initial position uncertainty.
%
%   Truth is the nominal initial condition; each Monte Carlo run starts its
%   filter from an estimate sampled from the initial covariance.

%% Setup
clear;
clc;
close('all');
example_folder = fileparts(mfilename('fullpath'));
addpath(example_folder);
addpath(fullfile(example_folder, '..', 'toolbox'));
addpath(fullfile(example_folder, '..', 'external', 'ephem_integrator', 'toolbox'));
import tetherFilterDemoSupport.*
rng(1, 'twister');

config = demoConfig();
if config.truth_model == "ephemeris"
    local_config = fullfile(example_folder, 'ephemeris-truth-config.json');
    config.ephemeris_parameters = Ephemeris.loadParameters(config, local_config);
end
if Coordinates.isPulsating(config)
    config.process_noise = PulsatingScenario.calibratedProcessNoise(config);
end
PlotOutput.preparePlotOutput(config);

%% Initialize and propagate the shared truth
[initial_state, initial_covariance, initial_factor] = ...
    Scenario.makeInitialEstimate(config);
scenario = Scenario.propagateScenario(initial_state, config);
Visualization.plotTruthTrajectory(scenario, config);

%% Run and display one filter realization
% Truth is the nominal initial condition; each trial's estimate is a sample
% drawn around it with the initial covariance.
sampled_state = Scenario.perturbInitialState(initial_state, initial_factor);
filter_run = Filter.runFilter(scenario, sampled_state, initial_covariance, config);
Visualization.reportFilterRun(filter_run, config);
Visualization.plotPredictionHistory(filter_run.history, config);

%% Repeat the filter and analyze its consistency
fprintf(['\nReference filter run complete. Starting %d Monte Carlo ' ...
         'runs...\n'], config.monte_carlo_runs);
monte_carlo = MonteCarlo.runMonteCarlo(scenario, initial_state, initial_covariance, ...
                                       initial_factor, filter_run, config);
fprintf('Monte Carlo runs complete. Generating reports and visualizations...\n');
Analysis.runMonteCarloAnalyses(Analysis.monteCarloAnalyses(), monte_carlo, config);

%% Scenario configuration
function config = demoConfig()
    % Physical, numerical, and plotting parameters for this example.
    config = tetherFilterDemoSupport.scenarioConfig();
    config.process_noise = struct('tension_psd', 1e-6, ...
                                  'transverse_psd', 1e-8, ...
                                  'body_3_acceleration_psd', 1e-8);

    config.measurement_mask = 2^8 - 1;
    config.ekf_iterations = 5;                % Max IEKF relinearizations per update
    config.residual_sigma_floor = 0.1;        % Residual sigma floor [x sensor sigma]
    config.monte_carlo_runs = 100;            % Full-EKF runs for NEES/ANEES/NIS
    config.nees_confidence = 0.95;
    config.corner_ellipse_sigma = 3;          % Mahalanobis radius of corner ellipses
    config.plot_samples_per_interval = 31;

    % Output mode per plot (keys listed in plotKeys):
    %   "off"  - skip the plot, including its data preparation
    %   "save" - render hidden, write an image to plot_output_folder, close it
    %   "show" - display on screen and leave open
    config.plot_modes = struct('prediction_history', "show", ...
                               'trajectory', "show", ...
                               'anees', "show", ...
                               'rmse', "show", ...
                               'innovations', "show", ...
                               'residuals', "show", ...
                               'corner', "off", ...
                               'relative_corner', "show");
    config.plot_output_folder = fullfile(fileparts(mfilename('fullpath')), ...
                                         '..', 'runs', 'tetherFilterDemo');
    config.plot_file_format = "png";
    config.plot_resolution = 150;             % dpi for saved images

    config.position_rows = 1:9;
    config.velocity_rows = 10:18;
    config.body_names = ["Counterweight (1)", ...
                         "Catch mechanism (2)", "Payload (3)"];
end
