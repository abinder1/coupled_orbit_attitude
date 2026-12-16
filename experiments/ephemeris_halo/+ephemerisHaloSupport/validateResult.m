% Copyright (c) 2026 Andrew Binder

function validation = validateResult(result, parameters, options)
    % VALIDATERESULT Independently check an epsilon-one shooting solution.
    %   validation = ephemerisHaloSupport.validateResult(result, parameters,
    %   options) repropagates every segment with pulsatingRotating, compares a
    %   retained ballistic arc with the shooting arcs, and independently
    %   propagates that ballistic arc in EMB-centered inertial coordinates.
    %   Errors above the configured solver-unit tolerance fail validation.
    if ~result.converged || result.path(end).epsilon ~= 1
        error('ephemerisHaloSupport:validateResult:IncompleteContinuation', ...
              'Validation requires a converged epsilon-one result.');
    end
    patches = result.patches;
    count = size(patches.states, 2);
    [first, last] = ephemerisHaloSupport.retainedArc(options);
    if first < 1 || last > count
        error('ephemerisHaloSupport:validateResult:InvalidRetainedArc', ...
              'The requested retained arc is outside the patch sequence.');
    end
    validateattributes(options.samples_per_segment, {'double'}, ...
                       {'real', 'finite', 'scalar', 'integer', 'positive'});

    % Repropagate every segment, then check one ballistic arc over the
    % retained patches against the shooting arcs and an inertial propagation.
    rhs = @(time, state) emframe.dynamics.pulsatingRotating(time, state, parameters);
    segments = propagateSegments(rhs, patches, parameters, options);
    ballistic = checkBallistic(rhs, segments, patches, [first, last], ...
                               parameters, options);

    maximum_segment = max(segments.error);
    maximum_epoch = max(segments.epoch_error);
    passed = maximum_segment <= options.validation_tolerance && ...
             maximum_epoch <= options.validation_tolerance && ...
             ballistic.cross_error <= options.validation_tolerance;
    validation = struct('passed', passed, 'segment_error', segments.error, ...
                        'segment_state_defect', segments.state_defect, ...
                        'segment_position_m', segments.position_m, ...
                        'epoch_error', segments.epoch_error, ...
                        'max_segment_error', maximum_segment, ...
                        'max_epoch_error', maximum_epoch, ...
                        'max_frame_error', ballistic.cross_error, ...
                        'ballistic_position_km', ballistic.position_km, ...
                        'ballistic_velocity_ms', ballistic.velocity_ms, ...
                        'retained_first', first, 'retained_last', last, ...
                        'times', segments.times, ...
                        'pulsating', segments.pulsating, ...
                        'emb_inertial', segments.inertial, ...
                        'retained_times', ballistic.times, ...
                        'ballistic_pulsating', ballistic.pulsating, ...
                        'ballistic_inertial', ballistic.inertial, ...
                        'inertial_arc', ballistic.inertial_arc);
end

function segments = propagateSegments(rhs, patches, parameters, options)
    % PROPAGATESEGMENTS Repropagate every segment; measure its defects and sample it.
    % segments holds per-segment error (state infinity norm), state_defect
    % [6 x segments], position_m (EMB inertial, m) and epoch_error, plus
    % times, pulsating and EMB inertial states sampled
    % options.samples_per_segment times per segment (shared patch epochs kept
    % once).
    count = size(patches.states, 2);
    samples = options.samples_per_segment;
    segment_error = zeros(1, count - 1);
    segment_state_defect = zeros(6, count - 1);
    segment_position_m = zeros(1, count - 1);
    epoch_error = zeros(1, count - 1);
    times = [];
    pulsating = zeros(6, 0);
    for k = 1:count - 1
        % Defects against the next patch, in solver units and inertial meters.
        start = patches.epochs(k);
        finish = start + patches.durations(k);
        solution = integrate(rhs, [start, finish], patches.states(:, k), ...
                             options.validation_ode);
        segment_state_defect(:, k) = solution.y(:, end) - patches.states(:, k + 1);
        segment_error(k) = norm(segment_state_defect(:, k), Inf);
        moon = parameters.ephemeris.moon(finish);
        propagated = emframe.orbit.pulsatingToEmbInertial(solution.y(:, end), moon);
        target = emframe.orbit.pulsatingToEmbInertial(patches.states(:, k + 1), moon);
        segment_position_m(k) = norm(propagated(1:3) - target(1:3)) * ...
                                options.length_scale * 1000;
        epoch_error(k) = abs(finish - patches.epochs(k + 1));

        % Dense samples; only the last segment keeps its end epoch.
        sample_times = linspace(start, finish, samples + 1);
        if k < count - 1
            sample_times = sample_times(1:end - 1);
        end
        times = [times, sample_times]; %#ok<AGROW>
        pulsating = [pulsating, deval(solution, sample_times)]; %#ok<AGROW>
    end
    segments = struct('error', segment_error, ...
                      'state_defect', segment_state_defect, ...
                      'position_m', segment_position_m, ...
                      'epoch_error', epoch_error, ...
                      'times', times, 'pulsating', pulsating, ...
                      'inertial', convertStates(times, pulsating, parameters));
end

function ballistic = checkBallistic(rhs, segments, patches, arc, parameters, options)
    % CHECKBALLISTIC Check one ballistic arc over the retained patches.
    % arc is [first, last] retained patch. The arc is propagated from the
    % first retained patch in pulsating coordinates and compared with the
    % corrected dense samples from propagateSegments, and propagated again
    % in EMB inertial coordinates as a frame cross-check. ballistic holds the
    % retained times, the arc's pulsating and inertial states, the inertial
    % arc, cross_error (solver units), and the largest position_km and
    % velocity_ms differences from the corrected trajectory.
    first = arc(1);
    last = arc(2);
    times = segments.times;
    retained = times >= patches.epochs(first) & times <= patches.epochs(last);
    retained_times = times(retained);
    solution = integrate(rhs, patches.epochs([first, last]), ...
                         patches.states(:, first), options.validation_ode);
    ballistic_pulsating = deval(solution, retained_times);
    ballistic_inertial = convertStates(retained_times, ballistic_pulsating, parameters);
    corrected_inertial = segments.inertial(:, retained);

    % The same arc propagated directly in EMB inertial coordinates.
    convert = @emframe.orbit.pulsatingToEmbInertial;
    start_inertial = convert(patches.states(:, first), ...
                             parameters.ephemeris.moon(patches.epochs(first)));
    inertial_rhs = @(time, state) emframe.dynamics.embInertial(time, state, parameters);
    inertial_solution = integrate(inertial_rhs, patches.epochs([first, last]), ...
                                  start_inertial, options.validation_ode);
    inertial_arc = deval(inertial_solution, retained_times);

    % Frame cross-check error, and the arc's distance from the corrected one.
    cross_difference = inertial_arc - ballistic_inertial;
    ballistic_difference = ballistic_inertial - corrected_inertial;
    length_unit = options.length_scale;
    velocity_unit = length_unit / options.time_scale;
    position_km = max(vecnorm(ballistic_difference(1:3, :), 2, 1)) * length_unit;
    velocity_ms = ...
        max(vecnorm(ballistic_difference(4:6, :), 2, 1)) * velocity_unit * 1000;
    ballistic = struct('times', retained_times, ...
                       'pulsating', ballistic_pulsating, ...
                       'inertial', ballistic_inertial, ...
                       'inertial_arc', inertial_arc, ...
                       'cross_error', max(abs(cross_difference), [], 'all'), ...
                       'position_km', position_km, 'velocity_ms', velocity_ms);
end

function solution = integrate(rhs, span, state, ode_options)
    % ode113 that errors instead of returning a propagation cut short.
    solution = ode113(rhs, span, state, ode_options);
    if solution.x(end) ~= span(end)
        error('ephemerisHaloSupport:validateResult:IncompletePropagation', ...
              'Validation propagation stopped before its final epoch.');
    end
end

function inertial = convertStates(times, states, parameters)
    % Convert pulsating states to EMB inertial, one epoch per column.
    inertial = zeros(size(states));
    convert = @emframe.orbit.pulsatingToEmbInertial;
    for k = 1:numel(times)
        inertial(:, k) = convert(states(:, k), parameters.ephemeris.moon(times(k)));
    end
end
