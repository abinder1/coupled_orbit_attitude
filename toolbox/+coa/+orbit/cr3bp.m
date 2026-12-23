% Copyright (c) 2026 Andrew Binder

function [acceleration, da_dp, da_dv] = cr3bp(state, mu)
    % CR3BP Evaluate the CR3BP acceleration in normalized rotating-frame coordinates.
    %   a = coa.orbit.cr3bp(state, mu) returns the 3x1 acceleration for
    %   state = [x; y; z; vx; vy; vz], where mu is the secondary's mass
    %   fraction. The primaries are at x = -mu and x = 1 - mu, with unit
    %   separation and angular rate.
    %   [a, da_dp, da_dv] = coa.orbit.cr3bp(state, mu) also returns the 3x3
    %   partial derivatives of the acceleration with respect to position
    %   and velocity.
    %   Implements eq:pf-cr3bp-geometry, eq:pf-cr3bp-acceleration,
    %   eq:pf-cr3bp-components, eq:pf-cr3bp-jacobian
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        state (6, 1) double
        mu (1, 1) double
    end

    % Extract position and velocity
    r = state(1:3);
    v = state(4:6);

    % The frame rotates at unit rate about +z: Wx^2 r is the centrifugal
    % term and 2 Wx v the Coriolis term.
    Wx = coa.util.skew([0; 0; 1]);
    Wx2 = Wx * Wx;

    % Derivative outputs are only computed when requested.
    if nargout > 1
        [gravity, gravity_dp] = coa.orbit.internal.pointMassGravity(r, mu);
        da_dp = gravity_dp - Wx2;
        da_dv = -2 * Wx;
    else
        gravity = coa.orbit.internal.pointMassGravity(r, mu);
    end

    acceleration = gravity - Wx2 * r - 2 * Wx * v;
end
