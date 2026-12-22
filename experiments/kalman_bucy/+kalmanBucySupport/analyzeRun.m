% Copyright (c) 2026 Andrew Binder

function analysis = analyzeRun(scenario, truth, states, covariances, settle_s)
    % ANALYZERUN Errors, NEES, innovation statistics and covariance health.
    %   analysis = kalmanBucySupport.analyzeRun(scenario, truth, states, ...
    %       covariances, settle_s)
    %   compares the filter output on truth.grid with the truth. Physical units:
    %   positions in m, velocities in mm/s, time in s.
    %     time_s          1xN grid times.
    %     position_error_m, position_sigma_m
    %                     9xN error x - x-hat and 1-sigma, bodies 1-3 by axis.
    %     velocity_error_mm_s, velocity_sigma_mm_s
    %                     The same for velocities.
    %     nees            1xN full-state NEES e' P^-1 e (18 dof).
    %     body_nees       3xN position NEES of each body (3 dof).
    %     axis_nees       3xN NEES of the rotating x, y and z position
    %                     components over the three bodies (3 dof each).
    %     innovation      9x(N-1) normalized innovation increments
    %                     (dz - h(x-hat) dt) / sqrt(R dt) over each record
    %                     interval, trapezoidal in h. For a consistent filter
    %                     they are white with unit variance, apart from the
    %                     O(H P H' dt / R) term.
    %     innovation_stats  mean, variance and autocorrelation at lags 1-10,
    %                     over intervals after settle_s seconds.
    %     min_eigenvalue  1xN smallest eigenvalue of P relative to its largest.
    %     body_position_rss_sigma_m  3xN RSS position sigma of each body.
    arguments
        scenario (1, 1) struct
        truth (1, 1) struct
        states (18, :) double
        covariances (18, 18, :) double
        settle_s (1, 1) double {mustBeNonnegative}
    end
    %| pragma Justify(metric, "function_length", "one pass over the run");

    meters = scenario.length_km * 1e3;
    millimeters_per_s = scenario.length_km * 1e6 / scenario.time_s;
    count = numel(truth.grid);
    errors = truth.states - states;
    sigmas = zeros(18, count);
    analysis.nees = zeros(1, count);
    analysis.body_nees = zeros(3, count);
    analysis.axis_nees = zeros(3, count);
    analysis.min_eigenvalue = zeros(1, count);
    for k = 1:count
        P = covariances(:, :, k);
        sigmas(:, k) = sqrt(diag(P));
        analysis.nees(k) = errors(:, k)' * (P \ errors(:, k));
        for body = 1:3
            rows = coa.util.positionRows(body);
            analysis.body_nees(body, k) = errors(rows, k)' * ...
                                          (P(rows, rows) \ errors(rows, k));
        end
        for axis_index = 1:3
            rows = axis_index:3:9;
            analysis.axis_nees(axis_index, k) = errors(rows, k)' * ...
                                                (P(rows, rows) \ errors(rows, k));
        end
        eigenvalues = eig(P);
        analysis.min_eigenvalue(k) = min(eigenvalues) / max(eigenvalues);
    end

    analysis.time_s = truth.grid * scenario.time_s;
    analysis.position_error_m = errors(1:9, :) * meters;
    analysis.position_sigma_m = sigmas(1:9, :) * meters;
    analysis.velocity_error_mm_s = errors(10:18, :) * millimeters_per_s;
    analysis.velocity_sigma_mm_s = sigmas(10:18, :) * millimeters_per_s;
    analysis.body_position_rss_sigma_m = zeros(3, count);
    for body = 1:3
        rows = coa.util.positionRows(body);
        analysis.body_position_rss_sigma_m(body, :) = ...
            sqrt(sum(analysis.position_sigma_m(rows, :).^2, 1));
    end

    % Innovation increments: dz~ minus the integral of (h(x-hat) - c).
    [~, H, R] = scenario.measurement_model(states(:, 1));
    step = diff(truth.grid);
    reference = deval(truth.reference, truth.grid, 1:18);
    residual = H * (states - reference);
    predicted = (residual(:, 1:end - 1) + residual(:, 2:end)) / 2 .* step;
    increments = diff(truth.offset_record, 1, 2) - predicted;
    analysis.innovation = increments ./ sqrt(diag(R) * step);

    settled = analysis.time_s(1:end - 1) >= settle_s;
    values = analysis.innovation(:, settled);
    stats.count = numel(values);
    stats.mean = mean(values(:));
    stats.variance = var(values(:));
    stats.autocorrelation = zeros(1, 10);
    centered = values - mean(values, 2);
    for lag = 1:10
        products = centered(:, 1:end - lag) .* centered(:, 1 + lag:end);
        stats.autocorrelation(lag) = mean(products(:)) / mean(centered(:).^2);
    end
    analysis.innovation_stats = stats;
end
