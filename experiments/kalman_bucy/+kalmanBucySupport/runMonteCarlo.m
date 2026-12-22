% Copyright (c) 2026 Andrew Binder

function monte_carlo = runMonteCarlo(scenarios, options, labels)
    % RUNMONTECARLO Independent filter runs for the consistency check.
    %   monte_carlo = kalmanBucySupport.runMonteCarlo(scenario, options)
    %   monte_carlo = kalmanBucySupport.runMonteCarlo(scenarios, options, labels)
    %   repeats options.monte_carlo_runs times, from the current rng state:
    %   draw an initial estimate from N(truth_state, P0), a truth realization
    %   and a measurement record (kalmanBucySupport.simulateTruth), then run
    %   coa.filter.kalmanBucy.runFilter with its defaults (information form and
    %   ode45 through the transient, covariance form and ode45 after).
    %   With several scenarios (1xK, differing only in the measurement noise
    %   PSD), each run filters every scenario from the same initial estimate
    %   and the same truth and noise draws, rescaled to that scenario's R
    %   (kalmanBucySupport.withNoise): common random numbers across cases.
    %   labels (1xK string) name the cases in the log.
    %   monte_carlo (1xK struct array) holds, per scenario,
    %     time_s        1xN grid times [s].
    %     nees          runs x N full-state NEES (18 dof).
    %     body_nees     runs x 3 x N position NEES per body (3 dof).
    %     axis_nees     runs x 3 x N NEES of each rotating axis (x, y, z)
    %                   over the three bodies (3 dof).
    %     innovation    runs x 9 x (N-1) normalized innovation increments.
    %     switch_time_s runs x 1 form switch times [s].
    %     seconds       runs x 1 filter wall time [s].
    %     failures      Messages of runs that errored (they are skipped).
    arguments
        scenarios (1, :) struct
        options (1, 1) struct
        labels (1, :) string = "run"
    end
    %| pragma Justify(metric, "function_length", "one loop and its log");

    runs = options.monte_carlo_runs;
    cases = numel(scenarios);
    if numel(labels) ~= cases
        labels = "case " + string(1:cases);
    end
    count = round(scenarios(1).duration / scenarios(1).record_step) + 1;
    empty.time_s = [];
    empty.nees = NaN(runs, count);
    empty.body_nees = NaN(runs, 3, count);
    empty.axis_nees = NaN(runs, 3, count);
    empty.innovation = NaN(runs, 9, count - 1);
    empty.switch_time_s = NaN(runs, 1);
    empty.seconds = NaN(runs, 1);
    empty.failures = strings(0, 1);
    monte_carlo = repmat(empty, 1, cases);
    filter_options = odeset('MaxStep', scenarios(1).record_step);
    loop_timer = tic;
    say = @kalmanBucySupport.reports.progressLog;
    for run = 1:runs
        say('  Monte Carlo run %d/%d: start', run, runs);
        estimate = scenarios(1).truth_state + ...
                   scenarios(1).initial_factor * randn(18, 1);
        truth = kalmanBucySupport.simulateTruth(scenarios(1), estimate, ...
                                                scenarios(1).duration);
        for k = 1:cases
            scenario = scenarios(k);
            [~, H, R] = scenario.measurement_model(estimate);
            truth = kalmanBucySupport.withNoise(truth, R, H);
            try
                timer = tic;
                run_filter = @coa.filter.kalmanBucy.runFilter;
                [states, covariances, info] = ...
                    run_filter(truth.grid, estimate, ...
                               scenario.initial_covariance, ...
                               truth.record, scenario.dynamics, ...
                               scenario.measurement_model, ...
                               scenario.switch_rate, ...
                               'transient_options', filter_options, ...
                               'steady_options', filter_options, ...
                               'breakpoints', truth.grid);
                monte_carlo(k).seconds(run) = toc(timer);
            catch failure
                monte_carlo(k).failures(end + 1) = sprintf('run %d: %s', run, ...
                                                           failure.message);
                say('  Monte Carlo run %d/%d, %s: FAILED: %s', ...
                    run, runs, labels(k), failure.message);
                continue
            end
            analysis = kalmanBucySupport.analyzeRun(scenario, truth, states, ...
                                                    covariances, 0);
            monte_carlo(k).nees(run, :) = analysis.nees;
            monte_carlo(k).body_nees(run, :, :) = analysis.body_nees;
            monte_carlo(k).axis_nees(run, :, :) = analysis.axis_nees;
            monte_carlo(k).innovation(run, :, :) = analysis.innovation;
            monte_carlo(k).switch_time_s(run) = info.switch_time * scenario.time_s;
            monte_carlo(k).time_s = analysis.time_s;

            % Per-run diagnostics and the running ANEES over all runs so far
            % (18 dof expected).
            transient = info.transient_stats;
            steady = info.steady_stats;
            if isempty(steady)
                steady = struct('nfevals', 0, 'nfailed', 0);
            end
            running = mean(monte_carlo(k).nees(1:run, :), 1, 'omitnan');
            say(['  Monte Carlo run %d/%d, %s: filter %.1f s, ', ...
                 'switch %.3g s, f-evals %d + %d, failed ', ...
                 'steps %d + %d'], run, runs, labels(k), ...
                monte_carlo(k).seconds(run), ...
                monte_carlo(k).switch_time_s(run), ...
                transient.nfevals, steady.nfevals, ...
                transient.nfailed, steady.nfailed);
            say(['      final NEES %.1f, run mean NEES %.1f, ', ...
                 'running ANEES (all runs, last time) %.1f'], ...
                analysis.nees(end), mean(analysis.nees, 'omitnan'), running(end));
        end
        say('  Monte Carlo run %d/%d done; about %.0f min left', run, runs, ...
            toc(loop_timer) / run * (runs - run) / 60);
    end
end
