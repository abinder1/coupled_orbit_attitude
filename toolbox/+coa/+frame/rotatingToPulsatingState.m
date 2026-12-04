% Copyright (c) 2026 Andrew Binder

function pulsating = ...
        rotatingToPulsatingState(rotating, separation, separation_rate, rate)
    % ROTATINGTOPULSATINGSTATE Convert a rotating-coordinate state to [rho; u].
    % The rotating velocity and separation rate are derivatives in the same
    % time units as the Kepler rate; u is d(rho)/d(lambda), with d(lambda)/dt = rate.
    arguments
        rotating (6, 1) double {mustBeReal, mustBeFinite}
        separation (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        separation_rate (1, 1) double {mustBeReal, mustBeFinite}
        rate (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
    end

    rho = rotating(1:3) / separation;
    u = (rotating(4:6) - separation_rate * rho) / (separation * rate);
    pulsating = [rho; u];
end
