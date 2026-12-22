% Copyright (c) 2026 Andrew Binder

function acceleration = earthMoonGravity(position, relative, force)
    % EARTHMOONGRAVITY Newton's law for the Earth and Moon, in inertial axes.
    %   acceleration = earthMoonGravity(position, relative, force) returns the
    %   3x1 acceleration at the 3x1 EMB-centered inertial position. relative
    %   is the Moon query [r, v, ...], which places the two bodies on either
    %   side of the EMB, and force holds earth_gm and moon_gm. An independent
    %   reference for coa.orbit.pulsatingEarthMoon.
    total_gm = force.earth_gm + force.moon_gm;
    to_earth = -force.moon_gm / total_gm * relative(:, 1) - position;
    to_moon = force.earth_gm / total_gm * relative(:, 1) - position;
    acceleration = force.earth_gm * to_earth / norm(to_earth)^3 + ...
                   force.moon_gm * to_moon / norm(to_moon)^3;
end
