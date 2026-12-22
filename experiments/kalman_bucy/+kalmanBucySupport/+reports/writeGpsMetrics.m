% Copyright (c) 2026 Andrew Binder

function file = writeGpsMetrics(results, options)
    % WRITEGPSMETRICS Position sigmas and errors of kalmanBucyGpsCases, as text.
    %   file = kalmanBucySupport.reports.writeGpsMetrics(results, options) writes
    %   metrics.txt into options.output_folder and returns its path. From the
    %   single realization of each case (results.cases(k).analysis), for every
    %   body and rotating axis:
    %     - the final sigma and error, and for body 3 the final sigma over the
    %       analytic steady one (kalmanBucySupport.body3SteadySigma);
    %     - the time from which sigma stays at or below each of a few limits
    %       (kalmanBucySupport.timeToStayBelow).
    %   The Monte Carlo consistency numbers are in report.md (writeGpsReport).
    arguments
        results (1, 1) struct
        options (1, 1) struct
    end

    limits_m = [1000, 500, 200, 100, 50, 20, 10, 5];
    axis_names = 'xyz';

    file = string(fullfile(options.output_folder, 'metrics.txt'));
    id = fopen(file, 'w');
    closer = onCleanup(@() fclose(id));
    put = @(varargin) fprintf(id, varargin{:});
    put('Position 1-sigma and error, one realization per case, %g s run.\n', ...
        options.duration_s);
    put('ratio: final sigma / analytic steady sigma (body 3 only).\n');
    put('Right-hand columns: time [s] from which sigma stays at or below the ');
    put('limit; NaN if it ends above it.\n');

    for k = 1:numel(results.case_info)
        analysis = results.cases(k).analysis;
        put('\n%s: fix sigma %s m\n', results.case_info(k).label, ...
            mat2str(results.case_info(k).sigma_m));
        put('%-6s%11s%11s%8s |', 'body', 'sigma [m]', 'error [m]', 'ratio');
        put('%8s', compose("%g m", limits_m));
        put('\n');

        for row = 1:9
            body = ceil(row / 3);
            axis_index = row - 3 * (body - 1);
            sigma = analysis.position_sigma_m(row, :);
            ratio = NaN;
            if body == 3
                ratio = sigma(end) / results.cases(k).steady_sigma_m(axis_index);
            end
            put('%d %-4s%11.4g%11.4g%8.3f |', body, axis_names(axis_index), ...
                sigma(end), analysis.position_error_m(row, end), ratio);
            put('%8.4g', kalmanBucySupport.timeToStayBelow(analysis.time_s, ...
                                                           sigma, limits_m));
            put('\n');
        end
    end
end
