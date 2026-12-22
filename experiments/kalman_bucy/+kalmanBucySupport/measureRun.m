% Copyright (c) 2026 Andrew Binder

function row = measureRun(run, label, family, form, solver, setting, reference, ...
                          meters, time_s, position)
    % MEASURERUN Time one run and compare it with the reference.
    % Logs the start and the outcome; a failed run becomes a row with NaN
    % measurements and the error message as status. Inputs:
    %   run        Handle, [states, covariances, stats] = run(); stats has
    %              fields switch_time, phase_fevals, fevals, failed_steps.
    %   label, family, form, solver, setting
    %              The row's first five cells, copied as given.
    %   reference  Struct kalmanBucySupport.runDifferences compares with.
    %   meters     Metres per solver length unit.
    %   time_s     Seconds per solver time unit.
    %   position   Progress label for the log, such as "3/40".
    % row is a 1x15 cell in the column order of compareMethods' tables.
    %| pragma Justify(metric, "parameters", "one table row");
    say = @kalmanBucySupport.reports.progressLog;
    say('  [%s] start  %s, setting %g', position, ...
        label, setting);
    try
        timer = tic;
        [states, covariances, stats] = run();
        seconds = toc(timer);
        differences = ...
            kalmanBucySupport.runDifferences(states, covariances, reference, meters);
        row = {label, family, form, solver, setting, stats.switch_time * time_s, ...
               stats.phase_fevals, stats.fevals, stats.failed_steps, seconds, ...
               differences.position_sigma, differences.final_m, ...
               differences.covariance, differences.min_eigenvalue, "ok"};
    catch failure
        row = {label, family, form, solver, setting, NaN, NaN, NaN, NaN, NaN, ...
               NaN, NaN, NaN, NaN, string(failure.message)};
    end
    if row{end} == "ok"
        say(['  [%s] done   %.2f s wall, %d f-evals ', ...
             '(%s in the transient), %d failed ', ...
             'steps, switch %s s'], position, row{10}, ...
            row{8}, num2str(row{7}), row{9}, ...
            num2str(row{6}, 4));
        say(['         error: %.3g sigma max, %.3g m ', ...
             'final; P: %.3g relative, min ', ...
             'eigenvalue ratio %.3g'], row{11}, ...
            row{12}, row{13}, row{14});
    else
        say('  [%s] FAILED %s', position, row{end});
    end
end
