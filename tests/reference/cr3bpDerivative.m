% Copyright (c) 2026 Andrew Binder

function derivative = cr3bpDerivative(state, mu)
    % CR3BPDERIVATIVE Time derivative of one CR3BP state, for ode113.
    %   derivative = cr3bpDerivative(state, mu) returns the 6x1
    %   [velocity; coa.orbit.cr3bp acceleration] of the 6x1 rotating-frame
    %   state [r; v], nondimensional, with Earth-Moon mass ratio mu. Tests
    %   integrate it with @(~, x) cr3bpDerivative(x, mu) as the plain-CR3BP
    %   reference that halo and homotopy code must reproduce.
    derivative = [state(4:6); coa.orbit.cr3bp(state, mu)];
end
