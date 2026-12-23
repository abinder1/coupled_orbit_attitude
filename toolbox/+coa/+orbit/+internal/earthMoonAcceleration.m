% Copyright (c) 2026 Andrew Binder

function [acceleration, da_dp, da_dv] = earthMoonAcceleration(state, terms)
    % EARTHMOONACCELERATION Earth-Moon acceleration of one body, inputs unchecked.
    %   [a, da_dp, da_dv] = coa.orbit.internal.earthMoonAcceleration(state, terms)
    %   is coa.orbit.pulsatingEarthMoon, which documents the outputs, for
    %   callers that run it at every ODE step: state is [rho; v] (6x1) and
    %   terms the coa.orbit.internal.earthMoonFrameTerms output at that time.
    %   Implements eq:pf-earth-moon-acceleration, eq:pf-earth-moon-jacobian
    %   (docs/derivations/pulsating_filter.tex).
    position = state(1:3);
    velocity = state(4:6);

    if nargout > 1
        [gravity, gravity_dp] = ...
            coa.orbit.internal.pointMassGravity(position, terms.mu);
        da_dp = terms.gravity_scale * gravity_dp + terms.da_dp;
        da_dv = terms.da_dv;
    else
        gravity = coa.orbit.internal.pointMassGravity(position, terms.mu);
    end

    acceleration = terms.gravity_scale * gravity + terms.da_dp * position + ...
                   terms.da_dv * velocity;
end
