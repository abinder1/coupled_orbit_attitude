% Copyright (c) 2026 Andrew Binder

function segment = propagateSegment(start_time, duration, state_0, epsilon, ...
                                    parameters, options)
    % PROPAGATESEGMENT Integrate a homotopy segment and its sensitivities.
    %   segment = coa.shooting.propagateSegment(start_time, duration, state_0,
    %   epsilon, parameters, Name=Value) integrates the homotopy dynamics for
    %   duration solver time units from the 6-by-1 pulsating state_0 at
    %   start_time. segment has the 6-by-1 final_state, the 6-by-6 stm, and
    %   the 6-by-1 final-state partials d_depsilon, d_dduration (the final
    %   derivative) and d_dstart. The start-epoch partial holds the initial
    %   state and duration fixed and uses a central difference, because the
    %   ephemeris dynamics are not autonomous.
    %   Name-value options: ode, an odeset struct with scalar AbsTol merged
    %   over AbsTol = RelTol = 1e-12; epoch_step, positive (default 1e-5).
    %   progress_fn, if supplied, receives the segment start and duration
    %   after each propagation. The prepared ephemeris must cover both shifts.
    %   Implements eq:hh-variational, eq:hh-segment-partials
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        start_time (1, 1) double {mustBeReal, mustBeFinite}
        duration (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        state_0 (6, 1) double {mustBeReal, mustBeFinite}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        parameters (1, 1) struct
        options.ode (1, 1) struct = struct()
        options.epoch_step (1, 1) double {mustBeFinite, mustBePositive} = 1e-5
        options.progress_fn = []
    end

    if ~isempty(options.progress_fn)
        validateattributes(options.progress_fn, {'function_handle'}, {'scalar'}, ...
                           mfilename, 'progress_fn');
    end
    ode_options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
    if ~isempty(fieldnames(options.ode))
        ode_options = odeset(ode_options, options.ode);
    end
    validateattributes(odeget(ode_options, 'AbsTol'), {'double'}, ...
                       {'real', 'finite', 'scalar', 'positive'}, ...
                       mfilename, 'ode.AbsTol');
    epoch_step = options.epoch_step;

    % The shifted start times must differ from start_time in floating point.
    if ~isfinite(start_time + epoch_step) || ...
            ~isfinite(start_time - epoch_step) || ...
            start_time + epoch_step == start_time || ...
            start_time - epoch_step == start_time
        error('coa:shooting:propagateSegment:InvalidEpochStep', ...
              'The epoch step must produce distinct finite start times.');
    end

    % Augmented state: [x; Phi(:); dx/d_epsilon], 48 rows (eq:hh-variational).
    initial = [state_0; reshape(eye(6), [], 1); zeros(6, 1)];
    rhs = @(time, augmented) augmentedDerivative(time, augmented, epsilon, parameters);
    solution = integrate(rhs, start_time, duration, initial, ode_options);
    final = solution.y(:, end);
    final_state = final(1:6);

    state_rhs = @(time, state) ...
        coa.shooting.homotopyDynamics(time, state, epsilon, parameters);
    plus = integrate(state_rhs, start_time + epoch_step, duration, ...
                     state_0, ode_options);
    minus = integrate(state_rhs, start_time - epoch_step, duration, ...
                      state_0, ode_options);
    segment = struct('final_state', final_state, ...
                     'stm', reshape(final(7:42), 6, 6), ...
                     'd_depsilon', final(43:48), ...
                     'd_dduration', state_rhs(start_time + duration, final_state), ...
                     'd_dstart', (plus.y(:, end) - minus.y(:, end)) / ...
                     (2 * epoch_step));
    if ~isempty(options.progress_fn)
        options.progress_fn(struct('start_time', start_time, 'duration', duration));
    end
end

function derivative = augmentedDerivative(time, augmented, epsilon, parameters)
    % d(Phi)/dt = A Phi and d(w)/dt = A w + df/d_epsilon, with A the state Jacobian.
    state = augmented(1:6);
    stm = reshape(augmented(7:42), 6, 6);
    sensitivity = augmented(43:48);
    [flow, jacobian, d_depsilon] = ...
        coa.shooting.homotopyDynamics(time, state, epsilon, parameters);
    derivative = [flow; reshape(jacobian * stm, [], 1); ...
                  jacobian * sensitivity + d_depsilon];
end

function solution = integrate(rhs, start_time, duration, initial, ode_options)
    % ode113 from start_time over duration; errors if it stops early.
    final_time = start_time + duration;
    if ~isfinite(final_time) || final_time <= start_time
        error('coa:shooting:propagateSegment:InvalidTimeSpan', ...
              'The segment end time must be finite and greater than its start.');
    end
    solution = ode113(rhs, [start_time, final_time], initial, ode_options);
    if solution.x(end) ~= final_time
        error('coa:shooting:propagateSegment:IncompletePropagation', ...
              'Integration did not reach the requested segment end time.');
    end
end
