% Copyright (c) 2026 Andrew Binder

function [patches, retained_index] = paddedReference(halo, period, retained_time, ...
                                                     parameters, options)
    % PADDEDREFERENCE Sample a halo with perigee at the first retained patch.
    %   [patches, retained_index] = ephemerisHaloSupport.paddedReference(
    %   halo, period, retained_time, parameters, options) places one Kepler
    %   revolution before retained_time and three after it, with the requested
    %   number of patches per revolution. The first retained patch is exactly
    %   at retained_time, not at an evenly spaced solver-time approximation.
    if options.padding_before ~= 1 || options.revolutions ~= 4 || ...
            options.retained_revolutions ~= 2
        error('ephemerisHaloSupport:paddedReference:InvalidPadding', ...
              'Step 10 requires one revolution before and three after perigee.');
    end
    frame = coa.frame.scales(retained_time, parameters);
    state = [halo(1:3); frame.rate * halo(4:6); 0];
    ode_options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12, ...
                         'Events', @(time, x) keplerEvent(time, x, -period));
    rhs = @(time, x) referenceDerivative(time, x, parameters);
    end_time = retained_time - 1.5 * period / frame.rate;
    solution = ode113(rhs, [retained_time, end_time], state, ode_options);
    if isempty(solution.xe)
        error('ephemerisHaloSupport:paddedReference:EventNotReached', ...
              'Backward reference did not reach one Kepler revolution.');
    end
    per_rev = options.per_revolution;
    epochs = linspace(solution.xe(end), retained_time, per_rev + 1);
    backward = deval(solution, epochs);
    states = backward(1:6, :);
    kepler_times = backward(7, :) + period;
    retained_index = per_rev + 1;
    current_time = retained_time;
    for k = 1:options.revolutions - options.padding_before
        frame = coa.frame.scales(current_time, parameters);
        current_halo = [states(1:3, end); states(4:6, end) / frame.rate];
        next = coa.shooting.discretizeReference(current_halo, period, 1, ...
                                                per_rev, current_time, parameters);
        states = [states, next.states(:, 2:end)];
        epochs = [epochs, next.epochs(2:end)];
        kepler_times = [kepler_times, period * k + next.kepler_times(2:end)];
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
