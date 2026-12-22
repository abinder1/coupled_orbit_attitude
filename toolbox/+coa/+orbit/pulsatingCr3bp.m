% Copyright (c) 2026 Andrew Binder

function [acceleration, da_dp, da_dv] = pulsatingCr3bp(state, mu, rate, rate_dot)
    % PULSATINGCR3BP CR3BP acceleration of a pulsating state in solver time.
    %   a = coa.orbit.pulsatingCr3bp(state, mu, rate, rate_dot) returns
    %   d^2(rho)/dt^2 for state = [rho; v], v = d(rho)/dt, when rho obeys the
    %   CR3BP in the Kepler-scaled time lambda with d(lambda)/dt = rate:
    %       a = rate^2 * cr3bp([rho; v / rate], mu) + (rate_dot / rate) * v.
    %   rate (positive) and rate_dot use the time unit of the state. This is
    %   the epsilon = 0 model of coa.shooting.homotopyRhs. It assumes a
    %   circular Moon orbit; coa.orbit.pulsatingEarthMoon does not.
    %   [a, da_dp, da_dv] = coa.orbit.pulsatingCr3bp(...) also returns the 3x3
    %   partial derivatives with respect to rho and v.
    %   Implements eq:pf-pulsating-cr3bp (docs/derivations/pulsating_filter.tex).
    arguments
        state (6, 1) double {mustBeReal, mustBeFinite}
        mu (1, 1) double {mustBeReal, mustBeFinite}
        rate (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        rate_dot (1, 1) double {mustBeReal, mustBeFinite}
    end

    % Velocity in Kepler time is d(rho)/d(lambda) = v / rate.
    v = state(4:6);
    kepler_state = [state(1:3); v / rate];

    % Chain rule: d/dv = (1 / rate) d/du, so rate^2 * kepler_du / rate.
    if nargout > 1
        [kepler_accel, kepler_dp, kepler_du] = coa.orbit.cr3bp(kepler_state, mu);
        da_dp = rate^2 * kepler_dp;
        da_dv = rate * kepler_du + (rate_dot / rate) * eye(3);
    else
        kepler_accel = coa.orbit.cr3bp(kepler_state, mu);
    end

    acceleration = rate^2 * kepler_accel + (rate_dot / rate) * v;
end
