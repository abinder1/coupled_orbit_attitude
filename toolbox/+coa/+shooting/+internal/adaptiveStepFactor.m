% Copyright (c) 2026 Andrew Binder

function [factor, diagnostic] = adaptiveStepFactor(iterations, omega, turn, settings)
    % ADAPTIVESTEPFACTOR Combine iteration and tangent-angle controls.
    %   Implements eq:hh-step-control.
    diagnostic = "";
    if iterations <= 1
        iteration_factor = 0.5;
    elseif isnan(omega)
        iteration_factor = 1;
        diagnostic = "progress ratio unavailable";
    elseif ~isfinite(omega) || omega < 0
        factor = 2;
        diagnostic = "invalid progress ratio";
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
    angle_factor = turn / settings.nominal_angle;
    factor = min(2, max(0.5, max(iteration_factor, angle_factor)));
end
