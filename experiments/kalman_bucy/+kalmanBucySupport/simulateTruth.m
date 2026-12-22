% Copyright (c) 2026 Andrew Binder

function truth = simulateTruth(scenario, initial_estimate, duration)
    % SIMULATETRUTH Truth trajectory and continuous measurement record.
    %   truth = kalmanBucySupport.simulateTruth(scenario, initial_estimate, ...
    %       duration)
    %   draws one realization (from the current rng state) of
    %     truth   dx = f(x) dt + G(x) dbeta,  x(0) = scenario.truth_state
    %     record  dz = H x dt + dv,  E[dv dv'] = R dt
    %   on [0, duration] (nondimensional), and returns:
    %     grid          1xN record times, spacing scenario.record_step.
    %     states        18xN truth states on grid.
    %     record        Handle [z~, c] = record(t) for coa.filter.kalmanBucy.runFilter:
    %                   z~ is the record minus the integral of
    %                   c = H x_ref(t), with x_ref the noise-free propagation
    %                   of initial_estimate (the filter's own prediction), so
    %                   K z~ stays small (see coa.filter.kalmanBucy.robustRhs).
    %     offset_record 9xN z~ on grid.
    %     reference     ode113 solution of x_ref.
    %     signal, unit_noise
    %                   9xN integral of H (x - x_ref) and a standard Brownian
    %                   path on grid, kept so kalmanBucySupport.withNoise can
    %                   rebuild the record for another R from the same draws.
    %   Process noise is piecewise constant over each record interval: on
    %   [t_k, t_k + dt) the truth obeys x-dot = f(x) + G(x) w_k / sqrt(dt) with
    %   w_k ~ N(0, I), whose increments have the covariance W dt of the
    %   continuous model. ode45 integrates each interval separately, so no step
    %   straddles a jump. The measurement noise is a Brownian path with
    %   intensity R sampled on grid: z~ is exact at the grid points and linear
    %   in between.
    arguments
        scenario (1, 1) struct
        initial_estimate (18, 1) double
        duration (1, 1) double {mustBePositive}
    end
    %| pragma Justify(metric, "function_length", "mostly help");

    step = scenario.record_step;
    count = round(duration / step);
    grid = (0:count) * step;
    grid(end) = duration;  % (0:count)*step can overshoot duration by roundoff
    [~, H, R] = scenario.measurement_model(initial_estimate);

    % Reference: the filter model's prediction from the initial estimate, with
    % the integral of H x_ref appended.
    timer = tic;
    say = @kalmanBucySupport.reports.progressLog;
    tight = odeset('RelTol', 1e-12, ...
                   'AbsTol', [1e-14 * ones(18, 1); 1e-18 * ones(9, 1)]);
    reference = ode113(@(t, y) [scenario.dynamics(t, y(1:18)); H * y(1:18)], ...
                       [0, duration], [initial_estimate; zeros(9, 1)], tight);
    reference_integral = deval(reference, grid, 19:27);
    reference_s = toc(timer);

    % Truth with piecewise-constant noise, interval by interval; the last nine
    % states accumulate the integral of H x.
    [~, factor] = scenario.noise_factor(scenario.truth_state);
    draws = randn(size(factor, 2), count);
    states = zeros(18, count + 1);
    truth_integral = zeros(9, count + 1);
    y = [scenario.truth_state; zeros(9, 1)];
    states(:, 1) = scenario.truth_state;
    last_report = tic;
    for k = 1:count
        if toc(last_report) >= 30
            say('    ... truth: segment %d/%d (%.0f%%)', ...
                k, count, 100 * k / count);
            last_report = tic;
        end
        forcing = draws(:, k) / sqrt(step);
        rhs = @(t, y) [truthRate(t, y(1:18), forcing, scenario); H * y(1:18)];
        solution = ode45(rhs, grid([k, k + 1]), y, tight);
        y = solution.y(:, end);
        states(:, k + 1) = y(1:18);
        truth_integral(:, k + 1) = y(19:27);
    end

    % Standard Brownian path on the grid; withNoise scales it to intensity R.
    truth.grid = grid;
    truth.states = states;
    truth.reference = reference;
    truth.signal = truth_integral - reference_integral;
    truth.unit_noise = [zeros(9, 1), cumsum(randn(9, count) * sqrt(step), 2)];
    truth = kalmanBucySupport.withNoise(truth, R, H);
    offset_record = truth.offset_record;

    % One summary line: timing, how far truth drifts from the filter's
    % reference, and how large the re-referenced record gets.
    meters = scenario.length_km * 1e3;
    drift_m = max(vecnorm(states(1:9, :) - deval(reference, grid, 1:9))) * meters;
    say(['  truth: %d segments of %g s, reference %.1f s ', ...
         '+ noise %.1f s wall; max |truth - ref| %.3g m, ', ...
         'max |z~| %.3g m s'], count, ...
        step * scenario.time_s, reference_s, ...
        toc(timer) - reference_s, drift_m, ...
        max(abs(offset_record), [], 'all') * meters * ...
        scenario.time_s);
end

function rate = truthRate(time, x, forcing, scenario)
    % Drift plus the piecewise-constant noise G(x) w / sqrt(dt).
    [~, factor] = scenario.noise_factor(x);
    rate = scenario.dynamics(time, x) + factor * forcing;
end
