% Copyright (c) 2026 Andrew Binder

function mu = massRatioFromGm(force)
    % MASSRATIOFROMGM Earth-Moon CR3BP mass ratio from the two gravitational parameters.
    %   mu = coa.orbit.massRatioFromGm(force) returns GM_Moon / (GM_Earth + GM_Moon)
    %   from force.earth_gm and force.moon_gm, in any one unit (the
    %   emframe.makeForceModel fields, or coa.sim.loadEphemeris's
    %   parameters.force). mu is dimensionless.
    %   Implements the mass ratio of eq:pf-kepler-rate
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        force (1, 1) struct
    end

    mu = force.moon_gm / (force.earth_gm + force.moon_gm);
end
