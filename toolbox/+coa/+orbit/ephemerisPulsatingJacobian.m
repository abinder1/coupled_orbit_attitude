% Copyright (c) 2026 Andrew Binder

function [da_drho, da_dv] = ...
        ephemerisPulsatingJacobian(time, pulsating, parameters)
    % EPHEMERISPULSATINGJACOBIAN Differentiate ephemeris pulsating acceleration.
    %   [da_drho, da_dv] = coa.orbit.ephemerisPulsatingJacobian(time, ...
    %   pulsating, parameters) returns the 3-by-3 partials of
    %   coa.orbit.ephemerisPulsatingAcceleration with respect to rho and
    %   d(rho)/dt, holding time fixed. pulsating is the 6-by-1 state [rho; v]
    %   and time a scalar, both in the units of parameters (prepared emframe
    %   dynamics).
    %   Implements eq:hh-ephemeris-jacobian
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        time (1, 1) double {mustBeReal, mustBeFinite}
        pulsating (6, 1) double {mustBeReal, mustBeFinite}
        parameters (1, 1) struct
    end

    % shortcut: central differences (~1e-10 relative, 12 RHS calls); replace
    % with analytic partials in emframe (plan Step 13) if correction stalls or
    % runtime dominates.
    da_drho = zeros(3);
    da_dv = zeros(3);
    evaluate_acceleration = @coa.orbit.ephemerisPulsatingAcceleration;
    for column = 1:6
        % A relative step near the cube root of eps balances truncation and
        % roundoff for a central difference; the floor of 1 keeps it nonzero.
        step = 1e-6 * max(1, abs(pulsating(column)));
        perturbation = zeros(6, 1);
        perturbation(column) = step;
        state_plus = pulsating + perturbation;
        state_minus = pulsating - perturbation;
        acceleration_plus = evaluate_acceleration(time, state_plus, parameters);
        acceleration_minus = evaluate_acceleration(time, state_minus, parameters);
        derivative = (acceleration_plus - acceleration_minus) / (2 * step);

        % Columns 1-3 perturb rho, columns 4-6 perturb v.
        if column <= 3
            da_drho(:, column) = derivative;
        else
            da_dv(:, column - 3) = derivative;
        end
    end
end
