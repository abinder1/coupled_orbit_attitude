% Copyright (c) 2026 Andrew Binder

% kalmanBucyGpsCases
%   The kalmanBucyDemo scenario re-run with realistic position-fix noise for
%   an Earth-Moon L1 user: GPS sidelobes only, and GPS plus lunar PNT
%   sidelobes under one receiver clock, each at the best and worst end of
%   the snapshot ranges (kalmanBucySupport.gpsCases). The noise is
%   anisotropic: sigma along the rotating x axis (close to the Earth-Moon
%   line) and across it on y and z, R = diag(sigma.^2) tau per body with
%   tau as in kalmanBucySupport.demoOptions.
%
%   Sections:
%     1. One realization per case, analysed in full (same truth, initial
%        estimate and noise draws for every case, rescaled to each R).
%     2. Monte Carlo consistency, every case filtered on the same truths
%        (common random numbers).
%   Filter: coa.filter.kalmanBucy.runFilter defaults (information form and ode45
%   through the transient, covariance form and ode45 after).
%   Output: figures (300-dpi PNG and .fig), report.md, metrics.txt and
%   results.mat in runs/kalmanBucyGpsCases/<timestamp>/.
%   If a run is cut short, run the script again: it repeats section 1 (a few
%   minutes) and continues section 2 after the last finished Monte Carlo run,
%   kept in runs/kalmanBucyGpsCases/checkpoint.mat until results.mat is saved.

%% Setup
clear;
close('all');

experiment_folder = fileparts(mfilename('fullpath'));
root_folder = fullfile(experiment_folder, '..', '..');
addpath(experiment_folder);
addpath(fullfile(root_folder, 'toolbox'));
import kalmanBucySupport.*

options = demoOptions();
options.output_folder = strrep(options.output_folder, 'kalmanBucyDemo', ...
                               'kalmanBucyGpsCases');
cases = gpsCases();
rng(options.seed, 'twister');
mkdir(options.output_folder);
demo_timer = tic;
say = @kalmanBucySupport.reports.progressLog;
say();  % elapsed-time origin

say('kalmanBucyGpsCases start');
say('Output: %s', options.output_folder);
say('MATLAB %s on %s, %d logical cores', version, computer, maxNumCompThreads);
say('Settings: %g s run, tau %g s, record step %g s, switch at %g /s, seed %d', ...
    options.duration_s, options.noise_tau_s, options.record_step_s, ...
    options.switch_rate_per_s, options.seed);
say('Monte Carlo: %d runs per case', options.monte_carlo_runs);

% One scenario per case; only the measurement noise differs.
for k = 1:numel(cases)
    case_options = options;
    case_options.noise_sigma_m = cases(k).sigma_m;
    scenarios(k) = makeScenario(case_options);  %#ok<SAGROW>
    [results.cases(k).body_3_q, results.cases(k).steady_sigma_m] = ...
        body3SteadySigma(scenarios(k), case_options);
    initial_rate = max(eig(scenarios(k).initial_covariance(1:9, 1:9) / ...
                           scenarios(k).noise_density)) / scenarios(k).time_s;
    say(['Case %d, %s: sigma %s m on x/y/z; measurement rate at start %.3g /s; ', ...
         'body 3 analytic steady sigma %s m'], k, cases(k).label, ...
        mat2str(cases(k).sigma_m), initial_rate, ...
        mat2str(results.cases(k).steady_sigma_m, 3));
end
results.settle_s = 120;
results.case_info = cases;
results.scenario = rmfield(scenarios(1), {'dynamics', 'measurement_model', ...
                                          'noise_factor'});

%% 1. One realization per case

say('== 1. One realization per case ==');
estimate = scenarios(1).truth_state + scenarios(1).initial_factor * randn(18, 1);
truth = simulateTruth(scenarios(1), estimate, scenarios(1).duration);
for k = 1:numel(cases)
    scenario = scenarios(k);
    [~, H, R] = scenario.measurement_model(estimate);
    truth = withNoise(truth, R, H);
    filter_options = odeset('MaxStep', scenario.record_step, 'OutputFcn', ...
                            kalmanBucySupport.reports.odeProgress(cases(k).label, ...
                                                                  scenario.time_s));
    say('Case %d, %s: filter start', k, cases(k).label);
    timer = tic;
    [states, covariances, info] = ...
        coa.filter.kalmanBucy.runFilter(truth.grid, estimate, ...
                                        scenario.initial_covariance, truth.record, ...
                                        scenario.dynamics, ...
                                        scenario.measurement_model, ...
                                        scenario.switch_rate, ...
                                        'transient_options', filter_options, ...
                                        'steady_options', filter_options, ...
                                        'breakpoints', truth.grid);
    analysis = analyzeRun(scenario, truth, states, covariances, results.settle_s);
    results.cases(k).analysis = analysis;
    results.cases(k).info = info;
    results.cases(k).switch_time_s = info.switch_time * scenario.time_s;
    results.cases(k).seconds = toc(timer);
    settled = analysis.time_s >= results.settle_s;
    say(['Case %d done in %.1f s: switch at %.4g s; f-evals %d + %d; ', ...
         'NEES mean %.2f after %g s (18 expected); innovations mean %.3f, ', ...
         'variance %.3f'], k, results.cases(k).seconds, ...
        results.cases(k).switch_time_s, info.transient_stats.nfevals, ...
        info.steady_stats.nfevals, mean(analysis.nees(settled)), ...
        results.settle_s, analysis.innovation_stats.mean, ...
        analysis.innovation_stats.variance);
    say('    final body 3 sigma %s m vs analytic %s m on x/y/z', ...
        mat2str(analysis.position_sigma_m(7:9, end)', 3), ...
        mat2str(results.cases(k).steady_sigma_m, 3));
end

%% 2. Monte Carlo consistency

say('== 2. Monte Carlo (%d runs x %d cases) ==', options.monte_carlo_runs, ...
    numel(cases));
checkpoint_file = fullfile(fileparts(options.output_folder), 'checkpoint.mat');
results.monte_carlo = runMonteCarlo(scenarios, options, [cases.label], ...
                                    checkpoint_file);
for k = 1:numel(cases)
    say('Case %d, %s: %d failed runs, filter time %.1f s mean', k, ...
        cases(k).label, numel(results.monte_carlo(k).failures), ...
        mean(results.monte_carlo(k).seconds, 'omitnan'));
end

%% Figures and report

say('== Figures and report ==');
results.figures = kalmanBucySupport.plots.makeGpsFigures(results, options);
results.figures(end + 1) = ...
    kalmanBucySupport.plots.gpsSigmaFigure(results, options);
report = kalmanBucySupport.reports.writeGpsReport(results, options);
kalmanBucySupport.reports.writeGpsMetrics(results, options);
save(fullfile(options.output_folder, 'results.mat'), 'results', 'options', '-v7.3');
delete(checkpoint_file);
say('Report: %s', report);
say('kalmanBucyGpsCases done in %.1f min', toc(demo_timer) / 60);
