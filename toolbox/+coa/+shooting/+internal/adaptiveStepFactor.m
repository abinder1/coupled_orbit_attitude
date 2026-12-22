% Copyright (c) 2026 Andrew Binder

function [factor, diagnostic, reject] = adaptiveStepFactor(iterations, omega, turn, ...
                                                           settings)
    % ADAPTIVESTEPFACTOR Combine iteration and tangent-angle controls.
    %   [factor, diagnostic, reject] = coa.shooting.internal.adaptiveStepFactor(
    %   iterations, omega, turn, settings) returns the deceleration factor f,
    %   clamped to [0.5, 2], so the next step is step / f. iterations is the
    %   corrector iteration count, omega the progress ratio from
    %   coa.shooting.internal.correctBordered (NaN if unavailable), turn the
    %   tangent turn angle in radians, and settings the pseudoArclength options
    %   (target_iterations, nominal_angle). diagnostic notes a missing or
    %   invalid ratio. reject is true only when the tangent turned
    %   by at least twice the nominal angle or the progress ratio is invalid:
    %   a converged step is otherwise kept, as in Den Heijer & Rheinboldt.
    %   Implements eq:hh-step-control
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        iterations (1, 1) double {mustBeInteger, mustBeNonnegative}
        omega (1, 1) double
        turn (1, 1) double
        settings (1, 1) struct
    end

    diagnostic = "";
    reject = false;
    % Zero or one iteration means the corrector barely worked: allow doubling.
    % With two or more, f = omega^((k_target - k) / (2 (k - 1))).
    if iterations <= 1
        iteration_factor = 0.5;
    elseif isnan(omega)
        iteration_factor = 1;
        diagnostic = "progress ratio unavailable";
    elseif ~isfinite(omega) || omega < 0
        factor = 2;
        diagnostic = "invalid progress ratio";
        reject = true;
        return
    else
        % omega = 0 means exact convergence: the limits of omega^exponent.
        exponent = (settings.target_iterations - iterations) / (2 * (iterations - 1));
        if omega == 0 && exponent < 0
            iteration_factor = Inf;
        elseif omega == 0 && exponent == 0
            iteration_factor = 1;
        else
            iteration_factor = omega^exponent;
        end
    end

    % The angle guard is the only asymptotic test that can reject a converged
    % step (Allgower & Georg Algorithm 6.1.10); the iteration factor only
    % shrinks the next step (Algorithm 6.2.1).
    angle_factor = turn / settings.nominal_angle;
    reject = angle_factor >= 2;
    factor = min(2, max(0.5, max(iteration_factor, angle_factor)));
end
