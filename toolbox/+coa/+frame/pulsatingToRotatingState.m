% Copyright (c) 2026 Andrew Binder

function rotating = ...
        pulsatingToRotatingState(pulsating, separation, separation_rate, rate)
    % PULSATINGTOROTATINGSTATE Convert [rho; u] to a rotating-coordinate state.
    % u is d(rho)/d(lambda); the rotating velocity is a coordinate derivative
    % in the same time units as the separation rate and Kepler rate, where
    % d(lambda)/dt = rate.
    arguments
        pulsating (6, 1) double {mustBeReal, mustBeFinite}
        separation (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        separation_rate (1, 1) double {mustBeReal, mustBeFinite}
        rate (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
    end

    rho = pulsating(1:3);
    u = pulsating(4:6);
    rotating = [separation * rho; separation_rate * rho + separation * rate * u];
end
