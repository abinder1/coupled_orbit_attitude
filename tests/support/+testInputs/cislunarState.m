% Copyright (c) 2026 Andrew Binder

function state = cislunarState()
    % CISLUNARSTATE One body's state between the Earth and the Moon.
    %   state = testInputs.cislunarState() returns the 6x1 [position;
    %   velocity] in nondimensional Earth-Moon rotating coordinates that the
    %   ephemeris, homotopy and scenario tests start from. It is a generic
    %   nearby state, not a periodic orbit.
    state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
end
