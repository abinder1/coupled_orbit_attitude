% Copyright (c) 2026 Andrew Binder

function [parameters, mu] = circularEphemerisInputs()
    % CIRCULAREPHEMERISINPUTS Unscaled unit-circle Earth-Moon dynamics fixture.
    %   [parameters, mu] = testInputs.circularEphemerisInputs() returns
    %   emframe dynamics parameters in which only the Earth and Moon act (GM
    %   1 - mu and mu) and the Moon moves on a unit circle at unit rate.
    %   Separation and Kepler rate are then 1, so the ephemeris dynamics
    %   reduce exactly to the CR3BP with mass ratio mu, which makes it a
    %   closed-form check of the homotopy code. mu is the JPL Earth-Moon value.
    mu = coa.orbit.earthMoonMassRatio();

    % The force model wants every body ID; only 399 and 301 are gravitating.
    ids = [10, 199, 299, 399, 301, 4:9];
    gm = ones(size(ids));
    gm(ids == 399) = 1 - mu;
    gm(ids == 301) = mu;
    constants = struct('ids', ids, 'gm', gm);
    force = emframe.makeForceModel(constants, [399, 301], false);
    ephemeris = struct('moon', @circularMoon, ...
                       'emb', @(~) zeros(3, 3), ...
                       'body_state', @(id, time) ...
                       testInputs.barycentricBodyState(id, circularMoon(time), mu), ...
                       'earth_acceleration', @(time) ...
                       circularEarthAcceleration(time, mu));
    parameters = struct('force', force, 'ephemeris', ephemeris);
end

function relative = circularMoon(time)
    % Earth-to-Moon position, velocity, acceleration and jerk columns.
    radial = [cos(time); sin(time); 0];
    transverse = [-sin(time); cos(time); 0];
    relative = [radial, transverse, -radial, -transverse];
end

function acceleration = circularEarthAcceleration(time, mu)
    % Earth's barycentric acceleration, -mu times the relative acceleration.
    relative = circularMoon(time);
    acceleration = -mu * relative(:, 3);
end
