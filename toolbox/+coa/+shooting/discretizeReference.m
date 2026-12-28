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
    tolerances = struct('relative', 1e-12, 'absolute', 1e-12);

    % Each pass integrates span_margin beyond the time the current Kepler rate
    % needs to reach the target, and restarts if the rate slowed; max_passes
    % is a guard against a rate that keeps slowing.
    span_margin = 1.1;
    max_passes = 20;
    leg_spans = zeros(max_passes, 2);
    leg_states = zeros(7, max_passes);
    current_time = start_time;

    for k = 1:max_passes
        frame = coa.frame.scales(current_time, parameters);
        span = span_margin * (target - state(7)) / frame.rate;
        end_time = current_time + span;
        if ~isfinite(end_time) || end_time <= current_time
            error('coa:shooting:discretizeReference:InvalidTimeSpan', ...
                  'The reference integration time span is not representable.');
        end
        leg_states(:, k) = state;
        [reached_time, state] = coa.compiled.call("keplerLeg", ...
                                                  [current_time, end_time], state, ...
                                                  target, parameters, tolerances);
        event_reached = ~isnan(reached_time);
        if event_reached
            end_time = reached_time;
        end
        leg_spans(k, :) = [current_time, end_time];
        current_time = end_time;
        if event_reached
            break
        end
    end
    if ~event_reached
        error('coa:shooting:discretizeReference:EventNotReached', ...
              'Reference integration did not reach the target Kepler time.');
    end

    % Patches are equally spaced in solver time, from the start to the event.
    epochs = linspace(start_time, current_time, count);
    samples = samplePatches(epochs, leg_spans(1:k, :), leg_states, ...
                            parameters, tolerances);
    patches = struct('states', samples(1:6, :), 'epochs', epochs, ...
                     'durations', diff(epochs), 'kepler_times', samples(7, :), ...
                     'start_time', start_time);
end

function samples = samplePatches(epochs, leg_spans, leg_states, parameters, tolerances)
    % The 7-by-n states (pulsating state, then Kepler time) at every epoch, each
    % from the integration leg that covers it. Row k of leg_spans is leg k's
    % start and end, and column k of leg_states its state at the start.
    samples = zeros(7, numel(epochs));
    for leg = 1:size(leg_spans, 1)
        span = leg_spans(leg, :);
        inside = epochs >= span(1) & epochs <= span(2);
        [times, ~, columns] = unique([span, epochs(inside)]);
        states = coa.compiled.call("keplerStates", times, leg_states(:, leg), ...
                                   parameters, tolerances);
        samples(:, inside) = states(:, columns(3:end));
    end
end
