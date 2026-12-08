% Copyright (c) 2026 Andrew Binder

function solution = propagate(time_span, state, epsilon, parameters, ode_options)
    % PROPAGATE Integrate the homotopy dynamics independently of the shooting code.
    %   solution = ephemerisHaloSupport.propagate(time_span, state, epsilon, ...
    %       parameters, ode_options) integrates coa.shooting.homotopyDynamics
    %   with ode113 from time_span(1) to time_span(2) in solver time units.
    %   state is the 6-by-1 pulsating state [rho; v] at time_span(1), epsilon the
    %   homotopy parameter, parameters the prepared scenario parameters, and
    %   ode_options an odeset struct. Returns the ode113 solution struct, for
    %   deval. Errors if the integration stops before time_span(2).
    rhs = @(time, x) coa.shooting.homotopyDynamics(time, x, epsilon, parameters);
    solution = ode113(rhs, time_span, state, ode_options);
    if solution.x(end) ~= time_span(end)
        error('ephemerisHaloSupport:IncompletePropagation', ...
              'Propagation stopped at t = %.17g before reaching t = %.17g.', ...
              solution.x(end), time_span(end));
    end
end
