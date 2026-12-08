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
    samples = options.samples_per_segment;
    validateattributes(samples, {'double'}, ...
                       {'real', 'finite', 'scalar', 'integer', 'positive'});
    ode_options = options.validation_ode;
    segment_error = zeros(1, count - 1);
    segment_state_defect = zeros(6, count - 1);
    segment_position_m = zeros(1, count - 1);
    epoch_error = zeros(1, count - 1);
    times = [];
    pulsating = zeros(6, 0);
    rhs = @(time, state) emframe.dynamics.pulsatingRotating(time, state, parameters);
    for k = 1:count - 1
        start = patches.epochs(k);
        finish = start + patches.durations(k);
        solution = integrate(rhs, [start, finish], patches.states(:, k), ode_options);
        segment_state_defect(:, k) = solution.y(:, end) - patches.states(:, k + 1);
        segment_error(k) = norm(segment_state_defect(:, k), Inf);
        moon = parameters.ephemeris.moon(finish);
        propagated = emframe.orbit.pulsatingToEmbInertial(solution.y(:, end), moon);
        target = emframe.orbit.pulsatingToEmbInertial(patches.states(:, k + 1), moon);
        segment_position_m(k) = norm(propagated(1:3) - target(1:3)) * ...
                                options.length_scale * 1000;
        epoch_error(k) = abs(finish - patches.epochs(k + 1));
        sample_times = linspace(start, finish, samples + 1);
        if k < count - 1
            sample_times = sample_times(1:end - 1);
        end
        times = [times, sample_times];
        pulsating = [pulsating, deval(solution, sample_times)];
    end
    dense_inertial = convertStates(times, pulsating, parameters);
    retained = times >= patches.epochs(first) & times <= patches.epochs(last);
    retained_times = times(retained);
    retained_pulsating = pulsating(:, retained);
    ballistic = integrate(rhs, patches.epochs([first, last]), ...
                          patches.states(:, first), ode_options);
    ballistic_pulsating = deval(ballistic, retained_times);
    ballistic_inertial = convertStates(retained_times, ballistic_pulsating, parameters);
    corrected_inertial = dense_inertial(:, retained);

    convert = @emframe.orbit.pulsatingToEmbInertial;
    start_inertial = convert(patches.states(:, first), ...
                             parameters.ephemeris.moon(patches.epochs(first)));
    inertial_rhs = @(time, state) emframe.dynamics.embInertial(time, state, parameters);
    inertial_solution = integrate(inertial_rhs, patches.epochs([first, last]), ...
                                  start_inertial, ode_options);
    inertial_arc = deval(inertial_solution, retained_times);
    cross_difference = inertial_arc - ballistic_inertial;
    ballistic_difference = ballistic_inertial - corrected_inertial;
    length_unit = options.length_scale;
    velocity_unit = length_unit / options.time_scale;
    cross_error = max(abs(cross_difference), [], 'all');
    ballistic_position_km = ...
        max(vecnorm(ballistic_difference(1:3, :), 2, 1)) * length_unit;
    ballistic_velocity_ms = ...
        max(vecnorm(ballistic_difference(4:6, :), 2, 1)) * velocity_unit * 1000;
    maximum_segment = max(segment_error);
    maximum_epoch = max(epoch_error);
    passed = maximum_segment <= options.validation_tolerance && ...
             maximum_epoch <= options.validation_tolerance && ...
             cross_error <= options.validation_tolerance;
    validation = struct('passed', passed, 'segment_error', segment_error, ...
                        'segment_state_defect', segment_state_defect, ...
                        'segment_position_m', segment_position_m, ...
                        'epoch_error', epoch_error, ...
                        'max_segment_error', maximum_segment, ...
                        'max_epoch_error', maximum_epoch, ...
                        'max_frame_error', cross_error, ...
                        'ballistic_position_km', ballistic_position_km, ...
                        'ballistic_velocity_ms', ballistic_velocity_ms, ...
                        'retained_first', first, 'retained_last', last, ...
                        'times', times, 'pulsating', pulsating, ...
                        'emb_inertial', dense_inertial, ...
                        'retained_times', retained_times, ...
                        'ballistic_pulsating', ballistic_pulsating, ...
                        'ballistic_inertial', ballistic_inertial, ...
                        'inertial_arc', inertial_arc);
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
