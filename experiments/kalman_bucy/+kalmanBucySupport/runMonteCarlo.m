% Copyright (c) 2026 Andrew Binder

function monte_carlo = runMonteCarlo(scenarios, options, labels, checkpoint_file)
    % RUNMONTECARLO Independent filter runs for the consistency check.
    %   monte_carlo = kalmanBucySupport.runMonteCarlo(scenario, options)
    %   monte_carlo = kalmanBucySupport.runMonteCarlo(scenarios, options, labels)
    %   monte_carlo = kalmanBucySupport.runMonteCarlo(___, checkpoint_file)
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
    %   With a checkpoint_file (.mat path), the results so far and the rng state
    %   are saved there after every run. A call that finds the file continues
    %   after its last finished run and returns what an uninterrupted call
    %   would (wall times aside). It must start from the same scenarios,
    %   options.monte_carlo_runs and rng state, or it errors. A change to the
    %   filter's code is not noticed: delete the file after one. The caller
    %   deletes the file once the results are safe.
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
        checkpoint_file (1, 1) string = ""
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
    say = @kalmanBucySupport.reports.progressLog;

    % Continue after the last run the checkpoint holds, if there is one.
    finished = 0;
    setup = checkpointSetup(scenarios, runs);
    if isfile(checkpoint_file)
        [monte_carlo, finished] = resumeCheckpoint(checkpoint_file, setup);
        say('  Resuming after run %d/%d from %s', finished, runs, checkpoint_file);
    end

    loop_timer = tic;
    for run = finished + 1:runs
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
        if checkpoint_file ~= ""
            saveCheckpoint(checkpoint_file, setup, monte_carlo, run);
        end
        say('  Monte Carlo run %d/%d done; about %.0f min left', run, runs, ...
            toc(loop_timer) / (run - finished) * (runs - run) / 60);
    end
end

function setup = checkpointSetup(scenarios, runs)
    % What fixes the results of a Monte Carlo: a checkpoint resumes only on the
    % same setup. The handles are left out: they never compare equal once
    % loaded, and the scenario's numbers already describe them.
    handles = {'dynamics', 'measurement_model', 'noise_factor'};
    setup = struct('scenarios', rmfield(scenarios, handles), 'runs', runs, ...
                   'rng_state', rng());
end

function [monte_carlo, finished] = resumeCheckpoint(file, setup)
    % Load the finished runs and put the rng where the last of them left it.
    checkpoint = load(file);
    if ~isequaln(checkpoint.setup, setup)
        error('kalmanBucySupport:runMonteCarlo:CheckpointMismatch', ...
              ['%s was saved with other scenarios, run count or rng state. ', ...
               'Move or delete it to start over.'], file);
    end
    monte_carlo = checkpoint.monte_carlo;
    finished = checkpoint.finished;
    rng(checkpoint.rng_state);
end

function saveCheckpoint(file, setup, monte_carlo, finished)
    % Write beside the old checkpoint, then swap: a crash while saving leaves
    % the old one whole.
    rng_state = rng();
    partial_file = file + ".partial";
    save(partial_file, 'setup', 'monte_carlo', 'finished', 'rng_state', '-mat');
    movefile(partial_file, file, 'f');
end
