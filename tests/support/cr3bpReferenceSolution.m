% Copyright (c) 2026 Andrew Binder

function solution = cr3bpReferenceSolution(state, mu, end_time)
    % CR3BPREFERENCESOLUTION Tight-tolerance plain-CR3BP arc, a test reference.
    %   solution = cr3bpReferenceSolution(state, mu, end_time) integrates the
    %   6x1 rotating-frame state [r; v] (nondimensional, Earth-Moon mass
    %   ratio mu) with ode113 from time 0 to end_time under
    %   [velocity; coa.orbit.cr3bp acceleration], and returns the ode113
    %   solution struct (solution.y, or deval(solution, times)). Halo and
    %   homotopy tests compare their states against it.
    arguments
        state (6, 1) double
        mu (1, 1) double
        end_time (1, 1) double
    end

    % One tolerance near the floor of double precision, the value the three
    % callers each used before, so the reference adds as little error as
    % ode113 allows to their 1e-10 and 1e-8 checks.
    reference_tolerance = 1e-13;

    options = odeset('RelTol', reference_tolerance, 'AbsTol', reference_tolerance);
    derivative = @(~, x) [x(4:6); coa.orbit.cr3bp(x, mu)];
    solution = ode113(derivative, [0, end_time], state, options);
end
