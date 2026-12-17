% Copyright (c) 2026 Andrew Binder

function state = measurementState()
    % MEASUREMENTSTATE Three-body state for the measurement and update tests.
    %   state = testInputs.measurementState() returns the 18x1
    %   [r1; r2; r3; v1; v2; v3] in nondimensional rotating coordinates at
    %   which the coa.meas models and coa.filter.ekfUpdate are checked. The
    %   bodies are apart and moving, so no line of sight or range is
    %   degenerate.
    state = [0.3; 0.2; 0.1; 0.35; 0.1; 0.15; -0.5; 0.4; 0.2; ...
             0.1; -0.2; 0.3; 0.05; 0.4; -0.1; 0.2; 0.1; -0.3];
end
