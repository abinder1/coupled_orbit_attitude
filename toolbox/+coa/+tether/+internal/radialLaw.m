% Copyright (c) 2026 Andrew Binder

function target = radialLaw(relative, frame, reference)
    % RADIALLAW Radial control law of the tether, inputs unchecked.
    %   target = coa.tether.internal.radialLaw(relative, frame, reference) is
    %   coa.tether.radialTarget, which documents the inputs and the target, for
    %   callers that run it at every ODE step. Coincident endpoints still error.
    %   Implements eq:pf-tether-dimensional-length, eq:pf-spring-damper-target,
    %   eq:pf-scaled-tether (docs/derivations/pulsating_filter.tex).
    d = relative(1:3);
    w = relative(4:6);
    pulsating_length = norm(d);
    if pulsating_length == 0
        error('coa:tether:radialTarget:Coincident', ...
              'Tether endpoints must be distinct.');
    end

    direction = d / pulsating_length;
    pulsating_rate = dot(direction, w);

    % Dimensional length = separation * pulsating length, and its product rule.
    tether_length = frame.separation * pulsating_length;
    tether_rate = frame.separation_rate * pulsating_length + ...
                  frame.separation * pulsating_rate;

    desired_accel = reference.acceleration - ...
                    reference.stiffness * (tether_length - reference.length) - ...
                    reference.damping * (tether_rate - reference.rate);

    target = struct('desired_accel', desired_accel, ...
                    'tether_length', tether_length, ...
                    'tether_rate', tether_rate, ...
                    'pulsating_length', pulsating_length, ...
                    'pulsating_rate', pulsating_rate, ...
                    'direction', direction);
end
