% Copyright (c) 2026 Andrew Binder

function printComparison(config, problem, runs)
    % PRINTCOMPARISON Side-by-side metrics for every Ldot.
    %   tetherDynamicsSupport.springDamper.printComparison(config, problem, runs)
    %   config comes from demoConfig, problem from makeProblem and runs from
    %   runCases.

    rates = config.length_rate_values_mps;
    omega = problem.omega_n_per_s;
    fprintf('\nInitial error: %+g km length, %+g m/s length rate\n', ...
            config.initial_length_error_km, config.initial_length_rate_error_mps);
    fprintf(['Critically damped: omega_n = %g * spin = %.4g rad/s, ' ...
             'k = %.4g 1/s^2, c = %.4g 1/s\n'], ...
            config.frequency_ratio, omega, omega^2, 2 * omega);
    fprintf('Settle tolerance: %g m\n\n', config.settle_tolerance_m);

    % One uncorrected and one critical row per Ldot.
    fprintf(['  Ldot   case          settle [h]  peak |e| [m]  final e [m]' ...
             '  final edot [m/s]  peak T [m/s^2]   steps  fevals  wall [s]\n']);

    max_theory_gap = 0;
    for r = 1:numel(rates)
        printRow(rates(r), 'uncorrected', runs.uncorrected{r});
        printRow(rates(r), 'critical', runs.critical{r});
        theory = tetherDynamicsSupport.springDamper.theoryError(runs.critical{r}, ...
                                                                omega);
        gap = max(abs(runs.critical{r}.length_error_m - theory));
        max_theory_gap = max(max_theory_gap, gap);
    end

    fprintf('\nMax |simulation - exact critical-damping theory|: %.3g m\n', ...
            max_theory_gap);
    fprintf('Critical-damping overshoot: %.3g %% at worst\n', ...
            max(cellfun(@(result) result.overshoot_percent, runs.critical)));
    all_runs = [runs.uncorrected; runs.critical];
    failed = sum(~cellfun(@(result) result.completed, all_runs));
    fprintf('Integration failures: %d\n', failed);
end

function printRow(rate, name, result)
    % One table row: Ldot [m/s], case name and the result's metrics.
    fprintf(['  %+5.2f  %-12s  %10.3g  %12.4g  %12.4g  %16.4g  %14.4g' ...
             '  %6d  %6d  %8.3g\n'], ...
            rate, name, result.settle_hours, result.peak_error_m, ...
            result.final_error_m, result.final_rate_error_mps, ...
            result.peak_tension_mps2, result.steps, ...
            result.function_evaluations, result.wall_time);
end
