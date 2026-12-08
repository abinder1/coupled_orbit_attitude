% Copyright (c) 2026 Andrew Binder

function [factor, diagnostic, reject] = adaptiveStepFactor(iterations, omega, turn, ...
                                                           settings)
    % ADAPTIVESTEPFACTOR Combine iteration and tangent-angle controls.
    %   [factor, diagnostic, reject] = coa.shooting.internal.adaptiveStepFactor(
    %   iterations, omega, turn, settings) returns the clamped deceleration
    %   factor for the next step. reject is true only when the tangent turned
    %   by at least twice the nominal angle or the progress ratio is invalid:
    %   a converged step is otherwise kept, as in Den Heijer & Rheinboldt.
    %   Implements eq:hh-step-control.
    diagnostic = "";
    reject = false;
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
