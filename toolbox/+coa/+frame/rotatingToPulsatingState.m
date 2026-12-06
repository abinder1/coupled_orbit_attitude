% Copyright (c) 2026 Andrew Binder

function pulsating = rotatingToPulsatingState(rotating, separation, separation_rate)
    % ROTATINGTOPULSATINGSTATE Convert a rotating-coordinate state to [rho; v].
    %   pulsating = coa.frame.rotatingToPulsatingState(rotating, separation,
    %   separation_rate) inverts coa.frame.pulsatingToRotatingState:
    %   rho = r / separation and v = d(rho)/dt. All rates use one time unit,
    %   physical or solver-scaled (docs/guides/pulsating_filter_math.md, section 3).
    arguments
        rotating (6, 1) double {mustBeReal, mustBeFinite}
        separation (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        separation_rate (1, 1) double {mustBeReal, mustBeFinite}
    end

    rho = rotating(1:3) / separation;
    v = (rotating(4:6) - separation_rate * rho) / separation;
    pulsating = [rho; v];
end
