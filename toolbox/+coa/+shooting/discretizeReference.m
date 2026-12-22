% Copyright (c) 2026 Andrew Binder

function patches = discretizeReference(halo_state, period, revolutions, ...
                                       per_revolution, start_time, parameters)
    % DISCRETIZEREFERENCE Sample the Kepler-rate CR3BP reference in solver time.
    %   patches = coa.shooting.discretizeReference(halo_state, period,
    %   revolutions, per_revolution, start_time, parameters) propagates the
    %   epsilon = 0 dynamics from the rotating CR3BP halo_state ([r; v] in
    %   CR3BP units, with period its CR3BP period) until the Kepler time
    %   reaches revolutions * period. It returns revolutions * per_revolution
    %   + 1 patches equally spaced in solver time: states (6-by-n pulsating),
    %   epochs, durations, kepler_times and start_time.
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

    % CR3BP velocities are per unit Kepler time; scaling by the Kepler rate
    % converts them to solver time. The seventh state integrates Kepler time.
    frame = coa.frame.scales(start_time, parameters);
    state = [halo_state(1:3); frame.rate * halo_state(4:6); 0];
    target = revolutions * period;
    count = revolutions * per_revolution + 1;
    if ~isfinite(target) || ~isfinite(count) || count > flintmax
        error('coa:shooting:discretizeReference:InvalidSize', ...
              'The target Kepler time and patch count must be representable.');
    end
    % Two decades below the 1e-10 patch continuity DiscretizeReferenceTest asks.
    integration_tolerance = 1e-12;
    ode_options = odeset('RelTol', integration_tolerance, ...
                         'AbsTol', integration_tolerance, ...
                         'Events', @(time, x) keplerEvent(time, x, target));
    rhs = @(time, x) referenceDerivative(time, x, parameters);

    % Each pass integrates span_margin beyond the time the current Kepler rate
    % needs to reach the target, and restarts if the rate slowed; max_passes
    % is a guard against a rate that keeps slowing.
    span_margin = 1.1;
    max_passes = 20;
    solutions = cell(1, max_passes);
    current_time = start_time;

    for k = 1:numel(solutions)
        frame = coa.frame.scales(current_time, parameters);
        span = span_margin * (target - state(7)) / frame.rate;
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

    % Patches are equally spaced in solver time, from the start to the event.
    epochs = linspace(start_time, solution.xe(end), count);
    samples = samplePatches(solutions(1:k), epochs);
    patches = struct('states', samples(1:6, :), 'epochs', epochs, ...
                     'durations', diff(epochs), 'kepler_times', samples(7, :), ...
                     'start_time', start_time);
end

function samples = samplePatches(solutions, epochs)
    % Sample every patch epoch from whichever integration pass covers it:
    % the 7-by-n augmented states (pulsating state, then Kepler time).
    samples = zeros(7, numel(epochs));
    sampled = false(size(epochs));
    for j = 1:numel(solutions)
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
end

function derivative = referenceDerivative(time, augmented, parameters)
    % The epsilon = 0 flow plus d(Kepler time)/dt = Kepler rate.
    frame = coa.frame.scales(time, parameters);
    flow = coa.shooting.homotopyDynamics(time, augmented(1:6), 0, parameters);
    derivative = [flow; frame.rate];
end

function [value, isterminal, direction] = keplerEvent(~, augmented, target)
    % Stop when the integrated Kepler time first rises through the target.
    value = augmented(7) - target;
    isterminal = 1;
    direction = 1;
end
