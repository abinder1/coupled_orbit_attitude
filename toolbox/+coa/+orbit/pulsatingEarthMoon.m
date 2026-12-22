% Copyright (c) 2026 Andrew Binder

function [acceleration, da_dp, da_dv] = pulsatingEarthMoon(state, frame)
    % PULSATINGEARTHMOON Exact Earth-Moon acceleration of a pulsating state.
    %   a = coa.orbit.pulsatingEarthMoon(state, frame) returns the 3x1
    %   d^2(rho)/dt^2 for state = [rho; v] (6x1), v = d(rho)/dt, of a body
    %   that feels only the Earth's and Moon's point-mass gravity, whatever
    %   the Moon's motion. The Earth-Moon distance may change and the frame
    %   may turn unevenly and tilt; no circular-orbit assumption is made.
    %   frame is coa.frame.scales output: separation, separation_rate,
    %   separation_accel, angular_velocity, angular_accel, rate and mu are
    %   used, in the time unit of the state.
    %   [a, da_dp, da_dv] = coa.orbit.pulsatingEarthMoon(...) also returns the
    %   3x3 partial derivatives with respect to rho and v at fixed time.
    %   Implements eq:pf-earth-moon-acceleration, eq:pf-earth-moon-jacobian
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        state (6, 1) double {mustBeReal, mustBeFinite}
        frame (1, 1) struct {mustBeEarthMoonFrame}
    end

    position = state(1:3);
    velocity = state(4:6);

    % Every term except gravity is linear in the state. The stretching unit
    % of length brings the separation's relative rates; the turning axes
    % bring the Coriolis, Euler and centrifugal terms.
    stretch_rate = frame.separation_rate / frame.separation;
    stretch_accel = frame.separation_accel / frame.separation;
    Wx = coa.util.skew(frame.angular_velocity);
    Wx_dot = coa.util.skew(frame.angular_accel);
    frame_dp = -stretch_accel * eye(3) - 2 * stretch_rate * Wx - Wx_dot - Wx * Wx;
    da_dv = -2 * stretch_rate * eye(3) - 2 * Wx;

    % GM / separation^3 = rate^2, so scaling unit-separation gravity by the
    % squared Kepler rate is exact.
    if nargout > 1
        [gravity, gravity_dp] = pointMassGravity(position, frame.mu);
        da_dp = frame.rate^2 * gravity_dp + frame_dp;
    else
        gravity = pointMassGravity(position, frame.mu);
    end

    acceleration = frame.rate^2 * gravity + frame_dp * position + da_dv * velocity;
end

function mustBeEarthMoonFrame(frame)
    % Finite frame quantities of the expected sizes, at a positive separation.
    for name = ["separation", "separation_rate", "separation_accel", "rate", "mu"]
        validateattributes(frame.(name), {'double'}, {'real', 'finite', 'scalar'}, ...
                           '', "frame." + name);
    end
    for name = ["angular_velocity", "angular_accel"]
        validateattributes(frame.(name), {'double'}, ...
                           {'real', 'finite', 'size', [3, 1]}, '', "frame." + name);
    end
    mustBePositive(frame.separation);
end
