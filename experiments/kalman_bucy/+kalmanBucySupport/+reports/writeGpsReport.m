% Copyright (c) 2026 Andrew Binder

function file = writeGpsReport(results, options)
    % WRITEGPSREPORT Markdown report of kalmanBucyGpsCases.
    %   file = kalmanBucySupport.reports.writeGpsReport(results, options) writes
    %   report.md into options.output_folder: settings, the noise cases, the
    %   single-realization results and the Monte Carlo consistency of each
    %   case, and returns its path.
    arguments
        results (1, 1) struct
        options (1, 1) struct
    end
    %| pragma Justify(metric, "function_length", "a report, top to bottom");

    file = string(fullfile(options.output_folder, 'report.md'));
    id = fopen(file, 'w');
    closer = onCleanup(@() fclose(id));
    put = @(varargin) fprintf(id, varargin{:});
    cases = results.case_info;

    put('# Kalman-Bucy filter with L1 GPS position-fix noise\n\n');
    put('Run %s. Scenario as kalmanBucyDemo (classical CR3BP, tethered bodies ', ...
        char(datetime('now')));
    put('1-2 and free body 3, %g s), filter at its defaults: information ', ...
        options.duration_s);
    put('form and ode45 through the transient, covariance form and ode45 after.\n\n');
    put('Noise: R = diag(sigma_x^2, sigma_y^2, sigma_z^2) x %g s per body, ', ...
        options.noise_tau_s);
    put('x along the rotating x axis (close to the Earth-Moon line from L1). ');
    put('Sigmas are the ends of the snapshot ranges in Table 7 of the lunar PNT ');
    put('DOP report (kalmanBucySupport.gpsCases). Monte Carlo: %d runs per case, ', ...
        options.monte_carlo_runs);
    put('the same truths and noise draws for every case.\n\n');

    put('| Case | sigma x / y / z [m] | Body 3 analytic steady sigma [m] |\n');
    put('|---|---|---|\n');
    for k = 1:numel(cases)
        put('| %s | %s | %s |\n', cases(k).label, mat2str(cases(k).sigma_m), ...
            mat2str(results.cases(k).steady_sigma_m, 3));
    end
    put('\n');

    put('## One realization\n\n');
    put('| Case | switch [s] | filter [s] | f-evals | NEES mean after %g s | ', ...
        results.settle_s);
    put('innovation mean / var | final body 3 sigma x/y/z [m] | ');
    put('final error per body [m] |\n');
    put('|---|---|---|---|---|---|---|---|\n');
    for k = 1:numel(cases)
        analysis = results.cases(k).analysis;
        info = results.cases(k).info;
        settled = analysis.time_s >= results.settle_s;
        put('| %s | %.3g | %.1f | %d + %d | %.2f | %.3f / %.3f | %s | %s |\n', ...
            cases(k).label, results.cases(k).switch_time_s, ...
            results.cases(k).seconds, info.transient_stats.nfevals, ...
            info.steady_stats.nfevals, mean(analysis.nees(settled)), ...
            analysis.innovation_stats.mean, analysis.innovation_stats.variance, ...
            mat2str(analysis.position_sigma_m(7:9, end)', 3), ...
            mat2str(vecnorm(reshape(analysis.position_error_m(:, end), 3, 3)), 3));
    end
    put('\n');

    put('## Monte Carlo consistency\n\n');
    put('Means over times after %g s; "in" is the share of those times inside ', ...
        results.settle_s);
    put('the two-sided 95%% bounds (about 95%% expected).\n\n');
    put('| Case | runs | full ANEES (18) | in | x / y / z ANEES (3) | in | ');
    put('body 1 / 2 / 3 ANEES (3) | innovation mean / var | failed |\n');
    put('|---|---|---|---|---|---|---|---|---|\n');
    for k = 1:numel(cases)
        mc = results.monte_carlo(k);
        runs = sum(~isnan(mc.nees(:, end)));
        settled = mc.time_s >= results.settle_s;
        [lower, upper] = coa.filter.meanChiSquareBounds(runs, 18, 0.95);
        anees = mean(mc.nees(:, settled), 1, 'omitnan');
        full_in = mean(anees >= lower & anees <= upper);
        [lower, upper] = coa.filter.meanChiSquareBounds(runs, 3, 0.95);
        axis_anees = squeeze(mean(mc.axis_nees(:, :, settled), 1, 'omitnan'));
        axis_in = mean(axis_anees >= lower & axis_anees <= upper, 2);
        body_anees = squeeze(mean(mc.body_nees(:, :, settled), 1, 'omitnan'));
        values = mc.innovation(:, :, settled(1:end - 1));
        values = values(~isnan(values));
        put('| %s | %d | %.2f | %.0f%% | %s | %s | %s | %.4f / %.4f | %d |\n', ...
            cases(k).label, runs, mean(anees), 100 * full_in, ...
            mat2str(mean(axis_anees, 2)', 3), ...
            strjoin(compose('%.0f%%', 100 * axis_in'), ' / '), ...
            mat2str(mean(body_anees, 2)', 3), mean(values), var(values), ...
            numel(mc.failures));
    end
    put('\n');
    for k = 1:numel(cases)
        for failure = results.monte_carlo(k).failures'
            put('- %s: %s\n', cases(k).label, failure);
        end
    end

    put('## Figures\n\n');
    for k = 1:numel(results.figures)
        [~, name, extension] = fileparts(results.figures(k));
        put('- %s%s\n', name, extension);
    end
end
