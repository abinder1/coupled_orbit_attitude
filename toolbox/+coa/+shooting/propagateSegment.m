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
    %   Name-value options: ode, an odeset struct with scalar RelTol and
    %   AbsTol, merged over 1e-12 for both; no other field may be set.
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
    tolerances = coa.compiled.odeTolerances(ode_options);
    final_time = start_time + duration;
    if ~isfinite(final_time) || final_time <= start_time
        error('coa:shooting:propagateSegment:InvalidTimeSpan', ...
              'The segment end time must be finite and greater than its start.');
    end

    ends = coa.compiled.call("homotopySegment", [start_time, final_time], state_0, ...
                             epsilon, parameters, tolerances);
    final = ends.final;
    stm = reshape(final(7:42), 6, 6);
    segment = struct('final_state', final(1:6), ...
                     'stm', stm, ...
                     'd_depsilon', final(43:48), ...
                     'd_dduration', ends.final_rate, ...
                     'd_dstart', ends.final_rate - stm * ends.start_rate);
    if ~isempty(options.progress_fn)
        options.progress_fn(struct('start_time', start_time, 'duration', duration));
    end
end
