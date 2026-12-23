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

    terms = coa.orbit.internal.earthMoonFrameTerms(frame);
    if nargout > 1
        [acceleration, da_dp, da_dv] = ...
            coa.orbit.internal.earthMoonAcceleration(state, terms);
    else
        acceleration = coa.orbit.internal.earthMoonAcceleration(state, terms);
    end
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
