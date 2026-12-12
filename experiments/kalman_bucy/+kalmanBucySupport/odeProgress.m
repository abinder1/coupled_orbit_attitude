% Copyright (c) 2026 Andrew Binder

function output_function = odeProgress(label, time_scale_s, interval_s)
    % ODEPROGRESS ODE OutputFcn that reports a long solver run as it goes.
    %   output_function = kalmanBucySupport.odeProgress(label, time_scale_s, ...
    %       interval_s)
    %   returns a handle for odeset('OutputFcn', ...). Every interval_s of
    %   wall time it prints, through progressLog, the label, the solver time
    %   reached [s] (nondimensional time times time_scale_s), the accepted
    %   steps, the solver restarts so far and the wall time of the run. It
    %   survives the restarts of coa.filter.kalmanBucyFilter (one 'init'
    %   per piece) and never stops the solver.
    arguments
        label (1, 1) string
        time_scale_s (1, 1) double {mustBePositive}
        interval_s (1, 1) double {mustBePositive} = 30
    end
    run_timer = tic;
    last_report = tic;
    steps = 0;
    restarts = 0;
    output_function = @Report_Progress;

    function status = Report_Progress(time, ~, flag)
        % Count steps and restarts; print at most once per interval.
        status = false;
        switch flag
            case 'init'
                restarts = restarts + 1;
            case ''
                steps = steps + numel(time);
                if toc(last_report) >= interval_s
                    simulated_s = time(end) * time_scale_s;
                    kalmanBucySupport.progressLog(['    ... %s: t = %.4g s, ', ...
                                                   '%d steps, %d restarts, ', ...
                                                   '%.0f s wall'], label, ...
                                                  simulated_s, steps, restarts, ...
                                                  toc(run_timer));
                    last_report = tic;
                end
        end
    end

end
