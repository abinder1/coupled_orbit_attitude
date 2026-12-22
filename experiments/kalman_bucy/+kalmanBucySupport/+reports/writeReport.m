% Copyright (c) 2026 Andrew Binder

function file = writeReport(results, options)
    % WRITEREPORT Markdown summary of every number the demo computes.
    %   file = kalmanBucySupport.reports.writeReport(results, options) writes
    %   report.md into options.output_folder and returns its path.
    arguments
        results (1, 1) struct
        options (1, 1) struct
    end
    %| pragma Justify(metric, "function_length", "a report, top to bottom");

    file = fullfile(options.output_folder, 'report.md');
    out = fopen(file, 'w');
    cleanup = onCleanup(@() fclose(out));
    scenario = results.scenario;
    analysis = results.analysis;
    put = @(varargin) fprintf(out, varargin{:});

    put('# Kalman-Bucy GNSS demo: run report\n\n');
    put('Generated %s by experiments/kalman_bucy/kalmanBucyDemo.m.\n\n', ...
        char(datetime('now')));

    put('## Settings\n\n');
    put('| Setting | Value |\n|---|---|\n');
    put('| Duration | %g s |\n', options.duration_s);
    put('| Dynamics | classical CR3BP, mu = %.15g, ', scenario.mu);
    put('tethered bodies 1-2 + free body 3 |\n');
    put('| Units | L = %.12g km, T = %.12g s |\n', scenario.length_km, scenario.time_s);
    put('| Measurement | positions of bodies 1-3, H = [I9 0] |\n');
    put('| Noise PSD R | (%s m)^2 x %g s = %s m^2 s on x/y/z, every body |\n', ...
        mat2str(options.noise_sigma_m, 4), options.noise_tau_s, ...
        mat2str(options.noise_sigma_m.^2 * options.noise_tau_s, 4));
    psd = options.process_noise_psd;
    put('| Process-noise PSDs | tension %g, transverse %g, ', ...
        psd.tension_psd, psd.transverse_psd);
    put('payload %g, common %g m^2/s^3 |\n', ...
        psd.body_3_acceleration_psd, psd.common_acceleration_psd);
    put('| Record / noise segment spacing | %g s (MaxStep of both solvers) |\n', ...
        options.record_step_s);
    put('| Solver switch | lambda_max(H P H'' R^-1) = %g /s |\n', ...
        options.switch_rate_per_s);
    sigma = scenario.config.initial_sigma;
    put('| Initial sigma | CoM %g km, %g m/s; ', sigma.com_position, ...
        sigma.com_velocity);
    put('relative %g km, %g m/s; ', sigma.relative_position, sigma.relative_velocity);
    put('payload %g km, %g m/s |\n', sigma.payload_position, sigma.payload_velocity);
    put('| Seed | %d |\n\n', options.seed);

    put('## Single run\n\n');
    put('Filter: information form through the transient, covariance form ');
    put('after, ode45 in both.\n\n');
    put('- Form switch at %.4g s.\n', results.switch_time_s);
    stats = results.info.transient_stats;
    put('- Transient: %d steps, %d failed, %d function evaluations, ', ...
        stats.nsteps, stats.nfailed, stats.nfevals);
    put('%.2f s.\n', results.info.transient_seconds);
    put('- Steady: %d steps, %d failed, %d function evaluations, %.2f s.\n', ...
        results.info.steady_stats.nsteps, results.info.steady_stats.nfailed, ...
        results.info.steady_stats.nfevals, results.info.steady_seconds);
    put('- Smallest eigenvalue of P over the run, relative to its largest: %.3g.\n', ...
        min(analysis.min_eigenvalue));
    settled = analysis.time_s >= results.settle_s;
    put('- NEES after %g s: mean %.2f (18 dof expected); ', results.settle_s, ...
        mean(analysis.nees(settled)));
    put('fraction of times above the ');
    put('chi-square 99.7%% point %.2f: %.1f%%.\n\n', chi2inv(0.997, 18), ...
        100 * mean(analysis.nees(settled) > chi2inv(0.997, 18)));

    put('| Body | Initial position error [m] | Final position error [m] | ');
    put('Final 1-sigma RSS [m] | Final velocity error [mm/s] | ');
    put('Final velocity 1-sigma RSS [mm/s] |\n');
    put('|---|---|---|---|---|---|\n');
    for body = 1:3
        rows = coa.util.positionRows(body);
        put('| %d | %.4g | %.3g | %.3g | %.3g | %.3g |\n', body, ...
            norm(analysis.position_error_m(rows, 1)), ...
            norm(analysis.position_error_m(rows, end)), ...
            analysis.body_position_rss_sigma_m(body, end), ...
            norm(analysis.velocity_error_mm_s(rows, end)), ...
            norm(analysis.velocity_sigma_mm_s(rows, end)));
    end
    put('\n');
    put('Steady-state check: a double integrator with acceleration PSD q and ');
    put('position PSD R has position variance sqrt(2) q^(1/4) R^(3/4) per axis. ');
    put('For body 3 ');
    put('(q = %.4g m^2/s^3) that is %s m 1-sigma on x/y/z; the filter ends at ', ...
        results.body_3_q, mat2str(results.steady_sigma_m, 3));
    put('%.3g, %.3g, %.3g m. Gravity-gradient terms make this approximate.\n\n', ...
        analysis.position_sigma_m(7:9, end));

    stats = analysis.innovation_stats;
    put('Innovations after %g s (%d increments): mean %.4f, variance %.4f ', ...
        results.settle_s, stats.count, stats.mean, stats.variance);
    put('(expected 0 and 1); autocorrelation at lags 1-10: %s; ', ...
        mat2str(stats.autocorrelation, 2));
    put('95%% white band +/- %.3f.\n\n', 2 / sqrt(stats.count / 9));

    put('## Method comparison\n\n');
    put('Each arc runs every method on the same realization and record. ');
    put('Position diff is the largest difference from the reference over the 1 s ');
    put('record times, per component in units of the reference 1-sigma; End diff ');
    put('is the position difference at the arc end. f-evals counts dynamics ');
    put('evaluations (Phase: in the transient phase only).\n\n');
    arcs = ["transient", "steady"];
    names = ["Transient arc: 0 to " + options.transient_window_s + ...
             " s from the 100 km prior (ODE methods switch to covariance/ode45)", ...
             "Steady arc: " + options.transient_window_s + " to " + ...
             (options.transient_window_s + options.steady_window_s) + ...
             " s, from the reference estimate"];
    references = ["information form + ode15s", "covariance form + ode45"];
    checks = ["covariance form + ode15s", "Hamiltonian form + ode45"];
    for a = 1:2
        table_ = results.comparison.(arcs(a));
        user = table_.Properties.UserData;
        put('### %s\n\n', names(a));
        put('Reference: %s at RelTol %g. Check: %s at the same tolerance differs ', ...
            references(a), options.reference_rel_tol, checks(a));
        put('by at most %.3g sigma in position (%.3g m at the end) ', ...
            user.agreement_sigma, user.agreement_m);
        put('and %.3g relative in P.\n\n', user.agreement_covariance);
        put('| Method | Setting | Switch [s] | Phase f-evals | f-evals | Failed | ');
        put('Wall [s] | Position diff [sigma] | End diff [m] | P rel. diff | ');
        put('min eig ratio | Status |\n');
        put('|---|---|---|---|---|---|---|---|---|---|---|---|\n');
        for row = 1:height(table_)
            put('| %s | %g | %.4g | %g | %g | %g | %.3g | %.3g | %.3g | %.3g | ', ...
                table_.method(row), table_.setting(row), table_.switch_time_s(row), ...
                table_.phase_fevals(row), table_.fevals(row), ...
                table_.failed_steps(row), table_.seconds(row), ...
                table_.position_error_sigma(row), ...
                table_.final_position_error_m(row), table_.covariance_error(row));
            put('%.3g | %s |\n', table_.min_eigenvalue(row), table_.status(row));
        end
        put('\n');
    end

    if isfield(results, 'monte_carlo')
        mc = results.monte_carlo;
        runs = sum(~isnan(mc.nees(:, end)));
        put('## Monte Carlo consistency (%d runs)\n\n', runs);
        settled = mc.time_s >= results.settle_s;
        [lower, upper] = coa.filter.meanChiSquareBounds(runs, 18, 0.95);
        anees = mean(mc.nees, 1, 'omitnan');
        inside = anees(settled) >= lower & anees(settled) <= upper;
        put('- Full-state ANEES after %g s: mean %.3f (dof 18), inside the 95%% ', ...
            results.settle_s, mean(anees(settled)));
        put('bounds [%.2f, %.2f] at %.1f%% of times (about 95%% expected).\n', ...
            lower, upper, 100 * mean(inside));
        [lower, upper] = coa.filter.meanChiSquareBounds(runs, 3, 0.95);
        for body = 1:3
            body_anees = squeeze(mean(mc.body_nees(:, body, :), 1, 'omitnan'))';
            inside = body_anees(settled) >= lower & body_anees(settled) <= upper;
            put('- Body %d position ANEES: mean %.3f (dof 3), inside [%.2f, %.2f] ', ...
                body, mean(body_anees(settled)), lower, upper);
            put('at %.1f%% of times.\n', 100 * mean(inside));
        end
        values = mc.innovation(:, :, settled(1:end - 1));
        values = values(~isnan(values));
        put('- All innovations after %g s: mean %.4f, variance %.4f (%d values).\n', ...
            results.settle_s, mean(values), var(values), numel(values));
        put('- Switch time: %.3g to %.3g s. ', min(mc.switch_time_s), ...
            max(mc.switch_time_s));
        put('Filter wall time per run: %.1f s mean.\n', mean(mc.seconds, 'omitnan'));
        put('- Failed runs: %d.\n', numel(mc.failures));
        for failure = mc.failures'
            put('  - %s\n', failure);
        end
        put('\n');
    end

    put('## Figures\n\n');
    for k = 1:numel(results.figures)
        [~, name, extension] = fileparts(results.figures(k));
        put('- %s%s\n', name, extension);
    end
end
