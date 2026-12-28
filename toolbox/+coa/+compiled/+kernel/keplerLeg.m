% Copyright (c) 2026 Andrew Binder

function [reached_time, end_state] = keplerLeg(span, state, target, parameters, ...
                                               tolerances)
    % KEPLERLEG When the CR3BP reference reaches a given Kepler time.
    %   [reached_time, end_state] = coa.compiled.kernel.keplerLeg(span, state, ...
    %       target, parameters, tolerances)
    % integrates coa.shooting.referenceRate from the 7x1 state ([rho; v], then
    % Kepler time) at span(1) toward span(2). It stops where the Kepler time
    % equals target: reached_time is that time, or NaN when span ends first, and
    % end_state the 7x1 state where it stopped. tolerances has fields relative
    % and absolute. Errors as coa.util.integrateToEnd does if the solver stops
    % for another reason.
    options = odeset('RelTol', tolerances.relative, 'AbsTol', tolerances.absolute, ...
                     'Events', @(time, x) keplerEvent(x, target));
    rhs = @(time, x) coa.shooting.referenceRate(time, x, parameters);
    asked = [span(1), (span(1) + span(2)) / 2, span(2)];
    [times, states, event_times, event_states] = ode113(rhs, asked, state, options);
    if ~isempty(event_times)
        reached_time = event_times(end);
        end_state = event_states(end, :).';
        return
    end
    reached_time = NaN;
    end_state = states(end, :).';
    if times(end) ~= span(2)
        error('coa:util:integrateToEnd:IncompletePropagation', ...
              'Propagation stopped at t = %.17g before reaching t = %.17g.', ...
              times(end), span(2));
    end
end

function [value, isterminal, direction] = keplerEvent(state, target)
    % Kepler time only grows with time, so it meets target once, either way.
    value = state(7) - target;
    isterminal = 1;
    direction = 0;
end
