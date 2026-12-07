% Copyright (c) 2026 Andrew Binder

function [parameters, mu] = circularEphemerisInputs()
    % CIRCULAREPHEMERISINPUTS Unscaled unit-circle Earth-Moon dynamics fixture.
    mu = 0.012150585609624;
    ids = [10, 199, 299, 399, 301, 4:9];
    gm = ones(size(ids));
    gm(ids == 399) = 1 - mu;
    gm(ids == 301) = mu;
    constants = struct('ids', ids, 'gm', gm);
    force = emframe.makeForceModel(constants, [399, 301], false);
    ephemeris = struct('moon', @circularMoon, ...
                       'emb', @(~) zeros(3, 3), ...
                       'body_state', @(id, time) circularBody(id, time, mu), ...
                       'earth_acceleration', @(time) ...
                       circularEarthAcceleration(time, mu));
    parameters = struct('force', force, 'ephemeris', ephemeris);
end

function relative = circularMoon(time)
    radial = [cos(time); sin(time); 0];
    transverse = [-sin(time); cos(time); 0];
    relative = [radial, transverse, -radial, -transverse];
end

function state = circularBody(id, time, mu)
    relative = circularMoon(time);
    if id == 399
        weight = -mu;
    elseif id == 301
        weight = 1 - mu;
    else
        error('circularEphemerisInputs:UnknownBody', ...
              'Unexpected body ID: %d.', id);
    end
    state = reshape(weight * relative(:, 1:2), 6, 1);
end

function acceleration = circularEarthAcceleration(time, mu)
    relative = circularMoon(time);
    acceleration = -mu * relative(:, 3);
end
