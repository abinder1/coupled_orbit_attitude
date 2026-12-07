% Copyright (c) 2026 Andrew Binder

function tether = pulsatingTetherState(rotating, parameters)
    % PULSATINGTETHERSTATE Convert the tether [p1; p2; v1; v2] to pulsating.
    % The input is fixed-scale rotating, at epoch zero.
    import coa.sim.*
    import coa.sim.internal.*
    frame = frameScales(0, parameters);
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
