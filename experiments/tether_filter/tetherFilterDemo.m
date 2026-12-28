% Copyright (c) 2026 Andrew Binder

% tetherFilterDemo
%   Demonstrates a continuous-prediction, discrete-update EKF for a tethered
%   three-body system, with evenly spaced measurement updates using all
%   implemented measurement groups. The last update occurs a configurable
%   margin before the end of the scenario (the payload rendezvous).
%
%   State ordering: x = [p1; p2; p3; v1; v2; v3], each block 3x1.
%     Body 1 = counterweight, 2 = catch mechanism, 3 = payload.
%   Ephemeris truth and the Earth-Moon filter use pulsating rotating coordinates;
%   v = d(rho)/d(tau), the pulsating velocity in solver time tau.
%   Ephemeris truth uses all 11 supported attractors and solar 1PN over the
%   configured window starting at ET 850243598.7593319 s. It requires local
%   DE440 files configured as in docs/guides/ephemeris_setup.md.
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
%
%   Settings: the scenario is coa.sim.ScenarioConfig; Monte Carlo and plot
%   settings are in tetherFilterSupport.demoOptions. Saved plots go to
%   runs/tether_filter/<timestamp>.

%% Setup
clear;
clc;
close('all');

% Paths: this folder (support package), the coa toolbox and emframe.
experiment_folder = fileparts(mfilename('fullpath'));
root_folder = fullfile(experiment_folder, '..', '..');
addpath(experiment_folder);
addpath(fullfile(root_folder, 'toolbox'));
addpath(fullfile(root_folder, 'external', 'ephem_integrator', 'toolbox'));
import tetherFilterSupport.*
import tetherFilterSupport.plots.*
import tetherFilterSupport.reports.*

coa.compiled.requireCurrent();
config = coa.sim.ScenarioConfig();
options = demoOptions();

% One seeded stream draws every sampled estimate and all measurement noise,
% so a run repeats exactly; the seed is printed with the results.
stream = RandStream("mt19937ar", "Seed", options.random_seed);
fprintf('Random seed: %d (mt19937ar)\n', options.random_seed);
parameters = coa.sim.loadEphemeris(config, coa.sim.ephemerisConfigPath());
coa.figures.checkModes(options.plot_modes, fieldnames(demoOptions().plot_modes));

%% Initialize and propagate the shared truth

[initial_state, initial_covariance, initial_factor] = ...
    coa.sim.makeInitialEstimate(config, parameters);
scenario = coa.sim.propagateScenario(initial_state, config, parameters);
plotTruthTrajectory(scenario, config, parameters, options);

%% Run and display one filter realization

% Truth is the nominal initial condition; each trial's estimate is a sample
% drawn around it with the initial covariance.
sampled_state = coa.sim.perturbInitialState(stream, initial_state, initial_factor);
filter_run = coa.sim.runFilter(stream, scenario, sampled_state, initial_covariance, ...
                               config, parameters, 'samples_per_interval', ...
                               options.plot_samples_per_interval);
reportFilterRun(filter_run, config);
plotPredictionHistory(filter_run.history, config, options);

%% Repeat the filter and analyze its consistency

fprintf(['\nReference filter run complete. Starting %d Monte Carlo ' ...
         'runs...\n'], options.monte_carlo_runs);
initial = struct('state', initial_state, 'covariance', initial_covariance, ...
                 'factor', initial_factor);
monte_carlo = coa.sim.runMonteCarlo(stream, scenario, initial, filter_run, ...
                                    config, parameters, ...
                                    'run_count', options.monte_carlo_runs, ...
                                    'nees_confidence', options.nees_confidence);
fprintf('Monte Carlo runs complete. Generating reports and visualizations...\n');
analyzeMonteCarlo(monte_carlo, config, options);
