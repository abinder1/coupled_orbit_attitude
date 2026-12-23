% Copyright (c) 2026 Andrew Binder

function terms = earthMoonFrameTerms(frame)
    % EARTHMOONFRAMETERMS Terms of the Earth-Moon model shared by every body.
    %   terms = coa.orbit.internal.earthMoonFrameTerms(frame) returns, for the
    %   coa.frame.scales output frame, what coa.orbit.internal.earthMoonAcceleration
    %   needs at that time whatever the body, so several bodies can share it:
    %     da_dp          3x3 partial of the frame's acceleration with respect to rho
    %     da_dv          3x3 partial with respect to v = d(rho)/dt
    %     gravity_scale  factor on gravity at unit separation and total GM
    %     mu             Moon's share of the Earth-Moon GM
    %   All are in the time unit of frame. Inputs are not checked: callers run
    %   it at every ODE step.
    %   Implements the frame terms of eq:pf-earth-moon-acceleration and
    %   eq:pf-earth-moon-jacobian (docs/derivations/pulsating_filter.tex).

    % Every term except gravity is linear in the state. The stretching unit
    % of length brings the separation's relative rates; the turning axes
    % bring the Coriolis, Euler and centrifugal terms.
    stretch_rate = frame.separation_rate / frame.separation;
    stretch_accel = frame.separation_accel / frame.separation;
    Wx = coa.util.skew(frame.angular_velocity);
    Wx_dot = coa.util.skew(frame.angular_accel);
    terms.da_dp = -stretch_accel * eye(3) - 2 * stretch_rate * Wx - Wx_dot - Wx * Wx;
    terms.da_dv = -2 * stretch_rate * eye(3) - 2 * Wx;

    % GM / separation^3 = rate^2, so scaling unit-separation gravity by the
    % squared Kepler rate is exact.
    terms.gravity_scale = frame.rate^2;
    terms.mu = frame.mu;
end
