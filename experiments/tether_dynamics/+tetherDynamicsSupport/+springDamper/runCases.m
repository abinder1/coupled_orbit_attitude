% Copyright (c) 2026 Andrew Binder

function runs = runCases(config, problem)
    % RUNCASES Integrate the uncorrected (k = c = 0) and critically damped tethers.
    %   runs = tetherDynamicsSupport.springDamper.runCases(config, problem)
    %   takes config from demoConfig and problem from makeProblem, and returns
    %   runs.uncorrected and runs.critical, one cell per Ldot.
    rates = config.length_rate_values_mps;
    stiffness = problem.omega_n^2;
    damping = 2 * problem.omega_n;
    runs.uncorrected = cell(numel(rates), 1);
    runs.critical = cell(numel(rates), 1);

    % Same Ldot and initial error for both gain pairs.
    fprintf('Integrating %d cases over %g hours...\n', 2 * numel(rates), ...
            config.duration_s / 3600);
    for r = 1:numel(rates)
        runs.uncorrected{r} = integrateCase(config, problem, rates(r), 0, 0);
        runs.critical{r} = integrateCase(config, problem, rates(r), ...
                                         stiffness, damping);
    end
end

function run = integrateCase(config, problem, rate_mps, stiffness, damping)
    % Integrate one gain pair and sample the error, force, and geometry history.
    rate = rate_mps * problem.rate_scale;
    case_args = struct('rate', rate, 'stiffness', stiffness, 'damping', damping);
    rhs = @(t, x) springDamperDynamics(t, x, problem, case_args);
    state_0 = initialState(config, problem, rate);

    % The uncorrected tether may fail to integrate; silence solver warnings
    % and record completion instead.
    warning_state = warning('off', 'all');
    restore_warnings = onCleanup(@() warning(warning_state));
    timer = tic;
    solution = ode113(rhs, [0, config.duration], state_0, config.ode_options);
    run.wall_time = toc(timer);
    clear restore_warnings;

    % Solver cost and the gains used.
    run.completed = solution.x(end) >= config.duration;
    run.steps = numel(solution.x) - 1;
    run.function_evaluations = solution.stats.nfevals;
    run.stiffness = stiffness;
    run.damping = damping;

    end_time = min(solution.x(end), config.duration);
    % Fine early samples resolve the correction transient, whose time scale is
    % 1/omega_n and can be well under the coarse sample spacing.
    early_time = min(end_time, config.early_hours * 3600 / config.time_scale);
    times = unique([linspace(0, end_time, config.sample_count), ...
                    linspace(0, early_time, 721)]);
    states = deval(solution, times);
    run = sampleHistory(run, config, problem, times, states, case_args);
end

function run = sampleHistory(run, config, problem, times, states, case_args)
    % Length error, rate error, tension, and geometry at the sample times.
    sample_count = numel(times);
    length_error = zeros(1, sample_count);
    rate_error = zeros(1, sample_count);
    length_value = zeros(1, sample_count);
    tension = zeros(1, sample_count);
    spin = zeros(1, sample_count);

    for k = 1:sample_count
        % Length and length-rate errors against the reference L(t).
        state = states(:, k);
        separation = state(4:6) - state(1:3);
        relative_velocity = state(10:12) - state(7:9);
        length_value(k) = norm(separation);
        line_of_sight = separation / length_value(k);
        reference = problem.length + case_args.rate * times(k);
        length_error(k) = length_value(k) - reference;
        rate_error(k) = dot(line_of_sight, relative_velocity) - case_args.rate;

        [~, tension(k)] = springDamperDynamics(times(k), state, problem, case_args);

        % Inertial spin about z: rotating-frame rate plus the frame rate of 1.
        angular_momentum = cross(separation, relative_velocity);
        spin(k) = angular_momentum(3) / sum(separation(1:2).^2) + 1;
    end

    % Histories in hours, km, m, m/s and m/s^2.
    run.hours = times * config.time_scale / 3600;
    run.length_km = length_value * config.length_scale;
    run.separation_km = (states(4:6, :) - states(1:3, :)) * config.length_scale;
    run.position_1_km = states(1:3, :) * config.length_scale;
    run.position_2_km = states(4:6, :) * config.length_scale;
    run.center_km = ((1 - problem.eta) * states(1:3, :) + ...
                     problem.eta * states(4:6, :)) * config.length_scale;
    run.spin_ratio = spin / problem.spin_rate;
    run.length_error_m = length_error * config.length_scale * 1e3;
    run.rate_error_mps = rate_error / problem.rate_scale;
    run.tension_mps2 = tension * problem.accel_scale;

    % Tension = feedforward (free accelerations and centripetal) + feedback.
    spring = case_args.stiffness * length_error;
    damper = case_args.damping * rate_error;
    run.spring_mps2 = spring * problem.accel_scale;
    run.damper_mps2 = damper * problem.accel_scale;
    run.feedforward_mps2 = (tension - spring - damper) * problem.accel_scale;
    run.correction_mps2 = run.spring_mps2 + run.damper_mps2;

    % Summary metrics. Overshoot is how far the error crosses to the other
    % side of zero, as a percentage of the initial error.
    initial_error = run.length_error_m(1);
    same_side = run.length_error_m * sign(initial_error);
    run.overshoot_percent = 100 * max(0, -min(same_side)) / abs(initial_error);
    run.final_error_m = run.length_error_m(end);
    run.final_rate_error_mps = run.rate_error_mps(end);
    run.peak_error_m = max(abs(run.length_error_m));
    run.peak_rate_error_mps = max(abs(run.rate_error_mps));
    run.peak_tension_mps2 = max(abs(run.tension_mps2));
    run.peak_correction_mps2 = max(abs(run.correction_mps2));
    run.settle_hours = settleTime(run.hours, run.length_error_m, ...
                                  config.settle_tolerance_m);
end

function settle = settleTime(hours, error_m, tolerance)
    % First time after which the error stays inside the tolerance (NaN if never).
    outside = find(abs(error_m) > tolerance, 1, 'last');
    if isempty(outside)
        settle = 0;
    elseif outside == numel(hours)
        settle = NaN;
    else
        settle = hours(outside + 1);
    end
end

function [state_derivative, tension] = springDamperDynamics(t, state, problem, ...
                                                            case_args)
    % Dynamics of [p1; p2; v1; v2] with the spring-damper tether.
    % Also returns the tension, for sampleHistory.
    body_1 = [state(1:3); state(7:9)];
    body_2 = [state(4:6); state(10:12)];
    args = {problem.eta, problem.length, case_args.rate, case_args.stiffness, ...
            case_args.damping, problem.accel_fn};
    spring_args = [{t, body_1, body_2}, args];

    % Four outputs also run the Jacobian work; the demo is not cost-critical.
    [acceleration, ~, ~, tension] = ...
        coa.tether.springDamperAccel(spring_args{:});
    state_derivative = [state(7:12); acceleration];
end

function state = initialState(config, problem, rate)
    % Tether state whose length and length rate are off from the reference.
    state = coa.tether.initialState(config.halo_state, ...
                                    problem.length + problem.length_error, ...
                                    problem.eta, problem.spin_rate, ...
                                    rate + problem.rate_error, ...
                                    config.tether_direction);
end
