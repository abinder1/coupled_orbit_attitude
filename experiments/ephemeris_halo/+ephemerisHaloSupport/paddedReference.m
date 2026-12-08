% Copyright (c) 2026 Andrew Binder

function [patches, retained_index] = paddedReference(halo, period, retained_time, ...
                                                     parameters, options)
    % PADDEDREFERENCE Sample a halo with perigee at the first retained patch.
    %   [patches, retained_index] = ephemerisHaloSupport.paddedReference(
    %   halo, period, retained_time, parameters, options) places the requested
    %   padding before the retained arc. The first retained patch is exactly at
    %   retained_time, not at an evenly spaced solver-time approximation.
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
    epochs = retained_time;
    states = state(1:6);
    kepler_times = options.padding_before * period;
    for k = 1:options.padding_before
        current_time = epochs(1);
        frame = coa.frame.scales(current_time, parameters);
        state = [states(:, 1); 0];
        end_time = current_time - 1.5 * period / frame.rate;
        solution = ode113(rhs, [current_time, end_time], state, ode_options);
        if isempty(solution.xe)
            error('ephemerisHaloSupport:paddedReference:EventNotReached', ...
                  'Backward reference did not reach one Kepler revolution.');
        end
        backward_epochs = linspace(solution.xe(end), current_time, per_rev + 1);
        backward = deval(solution, backward_epochs);
        epochs = [backward_epochs(1:end - 1), epochs];
        states = [backward(1:6, 1:end - 1), states];
        kepler_times = [(options.padding_before - k + 1) * period + ...
                        backward(7, 1:end - 1), kepler_times];
    end
    retained_index = options.padding_before * per_rev + 1;
    current_time = retained_time;
    for k = 1:options.revolutions - options.padding_before
        frame = coa.frame.scales(current_time, parameters);
        current_halo = [states(1:3, end); states(4:6, end) / frame.rate];
        next = coa.shooting.discretizeReference(current_halo, period, 1, ...
                                                per_rev, current_time, parameters);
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

function derivative = referenceDerivative(time, state, parameters)
    frame = coa.frame.scales(time, parameters);
    derivative = [coa.shooting.homotopyDynamics(time, state(1:6), 0, parameters); ...
                  frame.rate];
end

function [value, isterminal, direction] = keplerEvent(~, state, target)
    value = state(7) - target;
    isterminal = 1;
    direction = 0;
end
