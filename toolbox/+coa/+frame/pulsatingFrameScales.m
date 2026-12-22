% Copyright (c) 2026 Andrew Binder

function [separation, separation_rate, separation_accel, rate, rate_dot] = ...
        pulsatingFrameScales(relative, total_gm)
    % PULSATINGFRAMESCALES Earth-Moon separation and Kepler rate.
    %   [separation, separation_rate, separation_accel, rate, rate_dot] = ...
    %       coa.frame.pulsatingFrameScales(relative, total_gm)
    % relative has columns [position, velocity, acceleration]. total_gm and
    % all columns must use the same length and time units. The separation and
    % its derivatives come from emframe.orbit.earthMoonSeparation; rate =
    % sqrt(total_gm / separation^3) is the instantaneous Kepler rate, whose
    % square scales gravity in pulsating coordinates and which
    % coa.orbit.pulsatingCr3bp uses as its clock, and rate_dot its derivative.
    %   Implements eq:pf-kepler-rate (docs/derivations/pulsating_filter.tex).
    arguments
        relative (3, 3) double {mustBeReal, mustBeFinite}
        total_gm (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
    end

    [separation, separation_rate, separation_accel] = ...
        emframe.orbit.earthMoonSeparation(relative);

    % Kepler's third law at the current separation; differentiating
    % separation^(-3/2) gives rate_dot = -(3/2) rate * separation_rate / separation.
    rate = sqrt(total_gm / separation^3);
    rate_dot = -1.5 * rate * separation_rate / separation;
end
