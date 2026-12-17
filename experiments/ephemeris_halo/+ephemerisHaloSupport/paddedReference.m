% Copyright (c) 2026 Andrew Binder

function [patches, retained_index] = paddedReference(halo, period, retained_time, ...
                                                     parameters, options)
    % PADDEDREFERENCE Sample a halo with perigee at the first retained patch.
    %   [patches, retained_index] = ephemerisHaloSupport.paddedReference(
    %   halo, period, retained_time, parameters, options) places the requested
    %   padding before the retained arc. Each revolution starts from the same
    %   periodic halo phase, with velocity scaled by the local Kepler rate.
    %   The first retained patch is exactly at retained_time. The supplied halo
    %   and period must close to 1e-8 in rotating CR3BP state units.
    validateattributes(options.revolutions, {'double'}, ...
                       {'scalar', 'integer', 'positive', 'finite'});
    validateattributes(options.padding_before, {'double'}, ...
                       {'scalar', 'integer', 'nonnegative', 'finite'});
    validateattributes(options.retained_revolutions, {'double'}, ...
                       {'scalar', 'integer', 'positive', 'finite'});
    validateattributes(options.per_revolution, {'double'}, ...
                       {'scalar', 'integer', 'positive', 'finite'});
    if options.padding_before + options.retained_revolutions > options.revolutions
        error('ephemerisHaloSupport:paddedReference:InvalidPadding', ...
              'The retained arc and leading padding exceed the total revolutions.');
    end
    frame = coa.frame.scales(retained_time, parameters);
    state = [halo(1:3); frame.rate * halo(4:6); 0];
    ode_options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12, ...
                         'Events', @(time, x) keplerEvent(time, x, -period));
    rhs = @(time, x) referenceDerivative(time, x, parameters);
    per_rev = options.per_revolution;

    % Each backward leg integrates up to 1.5 revolutions at the local Kepler
    % rate, so the one-revolution Kepler-time event fires although the
    % rate varies along the leg.
    leg_overshoot = 1.5;
    epochs = retained_time;
    states = state(1:6);
    kepler_times = options.padding_before * period;
    for k = 1:options.padding_before
        current_time = epochs(1);
        frame = coa.frame.scales(current_time, parameters);
        state = [halo(1:3); frame.rate * halo(4:6); 0];
        end_time = current_time - leg_overshoot * period / frame.rate;
        solution = ode113(rhs, [current_time, end_time], state, ode_options);
        if isempty(solution.xe)
            error('ephemerisHaloSupport:paddedReference:EventNotReached', ...
                  'Backward reference did not reach one Kepler revolution.');
        end
        backward_epochs = linspace(solution.xe(end), current_time, per_rev + 1);
        backward = deval(solution, backward_epochs);
        frame = coa.frame.scales(backward_epochs(1), parameters);
        checkClosure(backward(1:6, 1), frame.rate, halo);
        backward(1:6, 1) = [halo(1:3); frame.rate * halo(4:6)];
        epochs = [backward_epochs(1:end - 1), epochs];
        states = [backward(1:6, 1:end - 1), states];
        kepler_times = [(options.padding_before - k + 1) * period + ...
                        backward(7, 1:end - 1), kepler_times];
    end
    retained_index = ephemerisHaloSupport.retainedArc(options);
    current_time = retained_time;
    for k = 1:options.revolutions - options.padding_before
        next = coa.shooting.discretizeReference(halo, period, 1, ...
                                                per_rev, current_time, parameters);
        frame = coa.frame.scales(next.epochs(end), parameters);
        checkClosure(next.states(:, end), frame.rate, halo);
        next.states(:, end) = [halo(1:3); frame.rate * halo(4:6)];
        states = [states, next.states(:, 2:end)];
        epochs = [epochs, next.epochs(2:end)];
        kepler_times = [kepler_times, ...
                        period * (options.padding_before + k - 1) + ...
                        next.kepler_times(2:end)];
        current_time = next.epochs(end);
    end
    patches = struct('states', states, 'epochs', epochs, ...
                     'durations', diff(epochs), 'kepler_times', kepler_times, ...
                     'start_time', epochs(1));
end

function checkClosure(state, rate, halo)
    % Error unless a revolution-end state matches the halo after unscaling velocity.
    rotating = [state(1:3); state(4:6) / rate];
    mismatch = norm(rotating - halo, Inf);
    if ~isfinite(mismatch) || mismatch > 1e-8
        error('ephemerisHaloSupport:paddedReference:NonperiodicHalo', ...
              'The halo does not close after one revolution (state mismatch %.3g).', ...
              mismatch);
    end
end

function derivative = referenceDerivative(time, state, parameters)
    % Epsilon-zero dynamics augmented with Kepler time, whose rate is the frame rate.
    frame = coa.frame.scales(time, parameters);
    derivative = [coa.shooting.homotopyDynamics(time, state(1:6), 0, parameters); ...
                  frame.rate];
end

function [value, isterminal, direction] = keplerEvent(~, state, target)
    % Terminal event when the accumulated Kepler time reaches target.
    value = state(7) - target;
    isterminal = 1;
    direction = 0;
end
