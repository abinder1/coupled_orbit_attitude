% Copyright (c) 2026 Andrew Binder

% kalmanBucyDemo
%   Extended Kalman-Bucy filter for the tethered three-body system with
%   continuous GNSS-like position measurements of all three bodies, over a
%   short (30-minute) arc.
%
%   Model: classical CR3BP (constant rotating frame), bodies 1 and 2 joined
%   by the critically damped spring-damper tether, body 3 free; process noise
%   from kalmanBucySupport.demoOptions' PSDs. The truth uses the same
%   model, so any inconsistency is a filter or integration error, not model
%   mismatch.
%
%   Measurement: dz = H x dt + dv with H = [I9 0] and noise power spectral
%   density R = (10 m)^2 x 10 s per axis. There is no sampling rate; the
%   continuous record is simulated as a Brownian path on a 1 s grid and
%   interpolated linearly.
%
%   Filter: the robust (Clark 1978) form of the Kalman-Bucy equations,
%   eq:kb-robust in docs/derivations/ekf_equations.tex, which removes the
%   white-noise term so MATLAB's ODE solvers apply. The 100 km prior makes
%   the gain collapse in the first second, so the run starts in the
%   information form (not stiff there) and switches to the covariance form
%   once lambda_max(H P H' R^-1) falls to 1 /s; ode45 throughout (the
%   coa.filter.kalmanBucy.runFilter defaults, chosen from section 2's comparison).
%
%   Sections:
%     1. One realization, analysed in full (errors, sigmas, innovations).
%     2. Method comparison on that realization (kalmanBucySupport.compareMethods):
%        every integration method (covariance, information, square-root and
%        Hamiltonian forms with ode15s or ode45 over a RelTol sweep; split step
%        and Euler-Maruyama over a step sweep) on the transient arc and on a
%        steady arc, against tight references. The transient arc leaves out
%        the Hamiltonian form with ode15s, which runFilter refuses.
%     3. Monte Carlo consistency (ANEES and innovations over many runs).
%   Settings: kalmanBucySupport.demoOptions. Output: figures (300-dpi PNG and
%   .fig), report.md and results.mat in runs/kalmanBucyDemo/<timestamp>/.

%% Setup
clear;
close('all');

experiment_folder = fileparts(mfilename('fullpath'));
root_folder = fullfile(experiment_folder, '..', '..');
addpath(experiment_folder);
addpath(fullfile(root_folder, 'toolbox'));
import kalmanBucySupport.*

options = demoOptions();
rng(options.seed, 'twister');
mkdir(options.output_folder);
demo_timer = tic;
say = @kalmanBucySupport.reports.progressLog;
say();  % elapsed-time origin

% Run header: where output goes, the software, and every setting.
say('kalmanBucyDemo start');
say('Output: %s', options.output_folder);
say('MATLAB %s on %s, %d logical cores', version, computer, ...
    maxNumCompThreads);
say(['Settings: %g s run, R = (%s m)^2 x %g s per x/y/z axis, record step ', ...
     '%g s, switch at %g /s, seed %d'], options.duration_s, ...
    mat2str(options.noise_sigma_m, 4), ...
    options.noise_tau_s, options.record_step_s, options.switch_rate_per_s, ...
    options.seed);
psd = options.process_noise_psd;
say(['Process-noise PSDs [m^2/s^3]: tension %g, transverse %g, payload %g, ', ...
     'common %g'], psd.tension_psd, psd.transverse_psd, ...
    psd.body_3_acceleration_psd, psd.common_acceleration_psd);
say(['Comparison: transient %g s, steady %g s, RelTol %s (reference %g), ', ...
     'split steps %s / %s s, Euler steps %s / %s s'], ...
    options.transient_window_s, options.steady_window_s, ...
    mat2str(options.comparison_rel_tols), options.reference_rel_tol, ...
    mat2str(options.transient_split_steps_s), ...
    mat2str(options.steady_split_steps_s), ...
    mat2str(options.transient_euler_steps_s), ...
    mat2str(options.steady_euler_steps_s));
say('Monte Carlo: %d runs', options.monte_carlo_runs);

scenario = makeScenario(options);
results.scenario = scenario;
results.settle_s = 120;
initial_rate = max(eig(scenario.initial_covariance(1:9, 1:9) * ...
                       inv(scenario.noise_density))) / scenario.time_s;
say(['Scenario: L = %.6g km, T = %.6g s; initial position sigma %s m; ', ...
     'measurement rate at start %.3g /s'], scenario.length_km, scenario.time_s, ...
    mat2str(sqrt(diag(scenario.initial_covariance(1:9, 1:9)))' * ...
            scenario.length_km * 1e3, 3), initial_rate);

%% 1. One realization

say('== 1. One realization ==');
estimate = scenario.truth_state + scenario.initial_factor * randn(18, 1);
say('Initial position error %s m', ...
    mat2str(vecnorm(reshape(estimate(1:9) - scenario.truth_state(1:9), 3, 3)) * ...
            scenario.length_km * 1e3, 3));
truth = simulateTruth(scenario, estimate, scenario.duration);
filter_options = odeset('MaxStep', scenario.record_step, 'OutputFcn', ...
                        kalmanBucySupport.reports.odeProgress("single run", ...
                                                              scenario.time_s));
say('Filter: information / ode45 -> covariance / ode45, default tolerances');
single_timer = tic;
[states, covariances, info] = ...
    coa.filter.kalmanBucy.runFilter(truth.grid, estimate, ...
                                    scenario.initial_covariance, ...
                                    truth.record, scenario.dynamics, ...
                                    scenario.measurement_model, ...
                                    scenario.switch_rate, ...
                                    'transient_options', filter_options, ...
                                    'steady_options', filter_options, ...
                                    'breakpoints', truth.grid);
results.info = info;
results.switch_time_s = info.switch_time * scenario.time_s;
say(['Filter done in %.1f s: switch at %.4g s; transient %d steps, %d failed, ', ...
     '%d f-evals, %d Jacobians (%.2f s); steady %d steps, %d failed, %d ', ...
     'f-evals (%.2f s)'], toc(single_timer), results.switch_time_s, ...
    info.transient_stats.nsteps, info.transient_stats.nfailed, ...
    info.transient_stats.nfevals, info.transient_stats.npds, ...
    info.transient_seconds, info.steady_stats.nsteps, ...
    info.steady_stats.nfailed, info.steady_stats.nfevals, info.steady_seconds);
results.analysis = analyzeRun(scenario, truth, states, covariances, results.settle_s);
analysis = results.analysis;
say('Final position error per body %s m; final 1-sigma RSS %s m', ...
    mat2str(vecnorm(reshape(analysis.position_error_m(:, end), 3, 3)), 3), ...
    mat2str(analysis.body_position_rss_sigma_m(:, end)', 3));
settled = analysis.time_s >= results.settle_s;
say(['After %g s: NEES mean %.2f (18 expected); innovation increments mean ', ...
     '%.3f, variance %.3f (0 and 1 expected)'], results.settle_s, ...
    mean(analysis.nees(settled)), analysis.innovation_stats.mean, ...
    analysis.innovation_stats.variance);

% Steady-state reference for body 3: double integrator per axis,
% sqrt(2) q^1/4 R^3/4.
[results.body_3_q, results.steady_sigma_m] = ...
    body3SteadySigma(scenario, options);
say('Body 3: q = %.4g m^2/s^3, predicted steady sigma %s m on x/y/z', ...
    results.body_3_q, mat2str(results.steady_sigma_m, 3));

%% 2. Method comparison

say('== 2. Method comparison ==');
results.comparison = compareMethods(scenario, truth, estimate, options);
shown = {'method', 'setting', 'fevals', 'seconds', 'position_error_sigma', ...
         'final_position_error_m', 'covariance_error', 'status'};
disp(results.comparison.transient(:, shown));
disp(results.comparison.steady(:, shown));

%% 3. Monte Carlo consistency

say('== 3. Monte Carlo (%d runs) ==', options.monte_carlo_runs);
results.monte_carlo = runMonteCarlo(scenario, options);
say('Monte Carlo done: %d failed runs, filter time %.1f s mean', ...
    numel(results.monte_carlo.failures), ...
    mean(results.monte_carlo.seconds, 'omitnan'));

%% Figures and report

say('== Figures and report ==');
results.figures = kalmanBucySupport.plots.makeFigures(results, options);
say('Figures written');
report = kalmanBucySupport.reports.writeReport(results, options);
save(fullfile(options.output_folder, 'results.mat'), 'results', 'options', '-v7.3');
say('Report: %s', report);
say('kalmanBucyDemo done in %.1f min', toc(demo_timer) / 60);
