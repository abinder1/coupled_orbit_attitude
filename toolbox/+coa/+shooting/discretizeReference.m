% Copyright (c) 2026 Andrew Binder

function patches = discretizeReference(halo_state, period, revolutions, ...
                                       per_revolution, start_time, parameters)
    % DISCRETIZEREFERENCE Sample the Kepler-rate CR3BP reference in solver time.
    %   patches = coa.shooting.discretizeReference(halo_state, period,
    %   revolutions, per_revolution, start_time, parameters) propagates until
    %   Kepler time reaches revolutions * period. It returns equally spaced
    %   solver-time states, epochs, durations, kepler_times and start_time.
    %   The ephemeris must cover the reference and an integration margin.
    %   Implements eq:hh-reference (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        halo_state (6, 1) double {mustBeReal, mustBeFinite}
        period (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        revolutions (1, 1) double {mustBeReal, mustBeFinite, ...
                                   mustBeInteger, mustBePositive}
        per_revolution (1, 1) double {mustBeReal, mustBeFinite, ...
                                      mustBeInteger, mustBePositive}
        start_time (1, 1) double {mustBeReal, mustBeFinite}
        parameters (1, 1) struct
    end

    frame = coa.sim.internal.frameScales(start_time, parameters);
    state = [halo_state(1:3); frame.rate * halo_state(4:6); 0];
    target = revolutions * period;
    count = revolutions * per_revolution + 1;
    if ~isfinite(target) || ~isfinite(count) || count > flintmax
        error('coa:shooting:discretizeReference:InvalidSize', ...
              'The target Kepler time and patch count must be representable.');
    end
    ode_options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12, ...
                         'Events', @(time, x) keplerEvent(time, x, target));
    rhs = @(time, x) referenceDerivative(time, x, parameters);
    solutions = cell(1, 20);
    current_time = start_time;

    for k = 1:numel(solutions)
        frame = coa.sim.internal.frameScales(current_time, parameters);
        span = 1.1 * (target - state(7)) / frame.rate;
        end_time = current_time + span;
        if ~isfinite(end_time) || end_time <= current_time
            error('coa:shooting:discretizeReference:InvalidTimeSpan', ...
                  'The reference integration time span is not representable.');
        end
        solution = ode113(rhs, [current_time, end_time], state, ode_options);
        solutions{k} = solution;
        if ~isempty(solution.xe)
            break
        end
        if solution.x(end) ~= end_time
            error('coa:shooting:discretizeReference:IncompletePropagation', ...
                  'Reference integration stopped before the event or interval end.');
        end
        current_time = solution.x(end);
        state = solution.y(:, end);
    end
    if isempty(solution.xe)
        error('coa:shooting:discretizeReference:EventNotReached', ...
              'Reference integration did not reach the target Kepler time.');
    end

    epochs = linspace(start_time, solution.xe(end), count);
    samples = zeros(7, count);
    sampled = false(1, count);
    for j = 1:k
        selected = epochs >= solutions{j}.x(1) & epochs <= solutions{j}.x(end);
        if any(selected)
            samples(:, selected) = deval(solutions{j}, epochs(selected));
            sampled(selected) = true;
        end
    end
    if ~all(sampled)
        error('coa:shooting:discretizeReference:SamplingFailed', ...
              'The integration solutions did not cover all requested patch epochs.');
    end
    patches = struct('states', samples(1:6, :), 'epochs', epochs, ...
                     'durations', diff(epochs), 'kepler_times', samples(7, :), ...
                     'start_time', start_time);
end

function derivative = referenceDerivative(time, augmented, parameters)
    frame = coa.sim.internal.frameScales(time, parameters);
    flow = coa.shooting.homotopyDynamics(time, augmented(1:6), 0, parameters);
    derivative = [flow; frame.rate];
end

function [value, isterminal, direction] = keplerEvent(~, augmented, target)
    value = augmented(7) - target;
    isterminal = 1;
    direction = 1;
end
