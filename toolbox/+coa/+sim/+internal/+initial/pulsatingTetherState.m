% Copyright (c) 2026 Andrew Binder

function tether = pulsatingTetherState(rotating, parameters)
    % PULSATINGTETHERSTATE Convert the tether [p1; p2; v1; v2] to pulsating.
    %   tether = coa.sim.internal.initial.pulsatingTetherState(rotating, ...
    %       parameters)
    % rotating is the 12x1 tether state in fixed-scale rotating nondimensional
    % units at epoch zero; parameters is coa.sim.loadEphemeris output. tether
    % is the same 12x1 state in pulsating coordinates.
    arguments
        rotating (12, 1) double
        parameters (1, 1) struct
    end

    frame = coa.frame.scales(0, parameters);
    [positions, velocities] = coa.util.splitState(rotating);
    for body = 1:2
        body_state = [positions(:, body); velocities(:, body)];
        pulsating = emframe.orbit.rotatingToPulsating(body_state, frame.separation, ...
                                                      frame.separation_rate);
        positions(:, body) = pulsating(1:3);
        velocities(:, body) = pulsating(4:6);
    end
    tether = coa.util.joinState(positions, velocities);
end
