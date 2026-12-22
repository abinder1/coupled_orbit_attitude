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
    %   state and duration fixed and uses the flow identity
    %   f(end) - stm * f(start), valid for nonautonomous dynamics.
    %   Name-value options: ode, an odeset struct with scalar AbsTol merged
    %   over AbsTol = RelTol = 1e-12.
    %   progress_fn, if supplied, receives the segment start and duration
    %   after each propagation. The prepared ephemeris must cover the segment.
    %   Implements eq:hh-variational, eq:hh-segment-partials
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        start_time (1, 1) double {mustBeReal, mustBeFinite}
        duration (1, 1) double {mustBeReal, mustBeFinite}
        state_0 (6, 1) double {mustBeReal, mustBeFinite}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        parameters (1, 1) struct
        options.ode (1, 1) struct = struct()
        options.progress_fn = []
    end

    if ~isempty(options.progress_fn)
        validateattributes(options.progress_fn, {'function_handle'}, {'scalar'}, ...
                           mfilename, 'progress_fn');
    end
    % Default: a decade below the correctors' default 1e-11 residual
    % tolerance (coa.shooting.internal.defaultTolerance), so a converged
    % residual is not integration error. Experiments loosen it for speed.
    default_tolerance = 1e-12;
    ode_options = odeset('RelTol', default_tolerance, 'AbsTol', default_tolerance);
    if ~isempty(fieldnames(options.ode))
        ode_options = odeset(ode_options, options.ode);
    end
    validateattributes(odeget(ode_options, 'AbsTol'), {'double'}, ...
                       {'real', 'finite', 'scalar', 'positive'}, ...
                       mfilename, 'ode.AbsTol');
    % Augmented state: [x; Phi(:); dx/d_epsilon], 48 rows (eq:hh-variational).
    initial = [state_0; reshape(eye(6), [], 1); zeros(6, 1)];
    rhs = @(time, augmented) augmentedDerivative(time, augmented, epsilon, parameters);
    solution = integrate(rhs, start_time, duration, initial, ode_options);
    final = solution.y(:, end);
    final_state = final(1:6);
    stm = reshape(final(7:42), 6, 6);

    state_rhs = @(time, state) ...
        coa.shooting.homotopyRhs(time, state, epsilon, parameters);
    final_rhs = state_rhs(start_time + duration, final_state);
    initial_rhs = state_rhs(start_time, state_0);
    segment = struct('final_state', final_state, ...
                     'stm', stm, ...
                     'd_depsilon', final(43:48), ...
                     'd_dduration', final_rhs, ...
                     'd_dstart', final_rhs - stm * initial_rhs);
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
        coa.shooting.homotopyRhs(time, state, epsilon, parameters);
    derivative = [flow; reshape(jacobian * stm, [], 1); ...
                  jacobian * sensitivity + d_depsilon];
end

function solution = integrate(rhs, start_time, duration, initial, ode_options)
    % ode113 from start_time over duration; errors if duration does not move
    % the time forward, or if ode113 stops early (coa.util.integrateToEnd).
    final_time = start_time + duration;
    if ~isfinite(final_time) || final_time <= start_time
        error('coa:shooting:propagateSegment:InvalidTimeSpan', ...
              'The segment end time must be finite and greater than its start.');
    end
    solution = coa.util.integrateToEnd(rhs, [start_time, final_time], initial, ...
                                       ode_options);
end
