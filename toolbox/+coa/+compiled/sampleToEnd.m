% Copyright (c) 2026 Andrew Binder

function states = sampleToEnd(rhs, times, state, ode_options)
    % SAMPLETOEND Integrate with ode113 and return the states at given times.
    %   states = coa.compiled.sampleToEnd(rhs, times, state, ode_options)
    %   integrates rhs(time, state) from times(1), where the nx1 state holds, to
    %   times(end), and returns the nxN states at the 1xN times (N >= 2, either
    %   direction). They equal deval of coa.util.integrateToEnd's solution,
    %   without keeping the solution's history, and MATLAB Coder can compile this.
    %   Errors as coa.util.integrateToEnd does if the solver stops early.
    asked = times;
    if numel(times) == 2
        % ode113 returns every step it takes when given two times only.
        asked = [times(1), (times(1) + times(2)) / 2, times(2)];
    end
    [reached, samples] = ode113(rhs, asked, state, ode_options);
    if numel(reached) ~= numel(asked) || reached(end) ~= asked(end)
        error('coa:util:integrateToEnd:IncompletePropagation', ...
              'Propagation stopped at t = %.17g before reaching t = %.17g.', ...
              reached(end), asked(end));
    end
    if numel(times) == 2
        states = samples([1, 3], :).';
    else
        states = samples.';
    end
end
