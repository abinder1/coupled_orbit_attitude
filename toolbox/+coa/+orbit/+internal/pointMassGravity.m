% Copyright (c) 2026 Andrew Binder

function [acceleration, gradient] = pointMassGravity(position, mu)
    % POINTMASSGRAVITY Earth and Moon gravity at unit separation and total GM.
    %   [acceleration, gradient] = ...
    %       coa.orbit.internal.pointMassGravity(position, mu) returns the 3x1
    %   gravitational acceleration at the 3x1 rotating position, with the
    %   primary (mass 1 - mu) at x = -mu and the secondary (mass mu) at
    %   x = 1 - mu, and its 3x3 partial derivative with respect to position.
    %   Multiply both by the squared Kepler rate to get them at another
    %   separation, for positions divided by it, in another time unit.
    %   Implements eq:pf-earth-moon-gravity and the gravity terms of
    %   eq:pf-cr3bp-acceleration and eq:pf-cr3bp-jacobian
    %   (docs/derivations/pulsating_filter.tex). Inputs are not checked: callers
    %   run it at every ODE step.
    re = position + [mu; 0; 0];
    rm = position - [1 - mu; 0; 0];

    ren = norm(re);
    rmn = norm(rm);

    reh = re / ren;
    rmh = rm / rmn;

    acceleration = -(1 - mu) * reh / ren^2 - mu * rmh / rmn^2;

    % Gravity-gradient tensors of each primary, only when requested.
    if nargout > 1
        I3 = eye(3);
        TE = (I3 - 3 * (reh * reh')) / ren^3;
        TM = (I3 - 3 * (rmh * rmh')) / rmn^3;
        gradient = -(1 - mu) * TE - mu * TM;
    end
end
