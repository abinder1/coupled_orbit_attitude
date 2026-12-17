% Copyright (c) 2026 Andrew Binder

function states = tetheredStates()
    % TETHEREDSTATES Three-body states for the tethered reference tests.
    %   states = testInputs.tetheredStates() returns a 1x2 cell of 18x1
    %   [r1; r2; r3; v1; v2; v3] states in nondimensional rotating
    %   coordinates, one in each half of the frame, with distinct bodies.
    states = {
              [0.3; 0.2; 0.1; 0.35; 0.1; 0.15; -0.5; 0.4; 0.2; ...
               0.01; -0.03; 0.04; -0.02; 0.05; 0.0; 0.1; 0.0; -0.1], ...
              [-0.8; 0.5; -0.2; -0.7; 0.45; -0.25; 0.6; -0.3; 0.1; ...
               0.1; 0.2; -0.3; 0.0; 0.1; 0.2; -0.05; 0.15; 0.0]
             };
end
