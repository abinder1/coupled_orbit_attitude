% Copyright (c) 2026 Andrew Binder

function mu = jplMassRatio()
    % JPLMASSRATIO JPL's published Earth-Moon CR3BP mass ratio.
    %   mu = coa.orbit.jplMassRatio() returns 0.012150585609624, the mass
    %   ratio for CR3BP-only runs that load no ephemeris. Runs on the DE440
    %   dynamics take coa.orbit.massRatioFromGm of the loaded GMs instead,
    %   which differs by 1e-7 relative. mu is dimensionless.
    mu = 0.012150585609624;
end
