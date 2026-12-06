% Copyright (c) 2026 Andrew Binder

function tether = pulsatingTetherState(rotating, parameters)
    % PULSATINGTETHERSTATE Convert the tether [p1; p2; v1; v2] to pulsating.
    % The input is fixed-scale rotating, at epoch zero.
    import coa.sim.*
    import coa.sim.internal.*
    frame = frameScales(0, parameters);
    convert = @emframe.orbit.rotatingToPulsating;
    x1 = convert([rotating(1:3); rotating(7:9)], frame.separation, ...
                 frame.separation_rate);
    x2 = convert([rotating(4:6); rotating(10:12)], frame.separation, ...
                 frame.separation_rate);
    tether = [x1(1:3); x2(1:3); x1(4:6); x2(4:6)];
end
