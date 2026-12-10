% Copyright (c) 2026 Andrew Binder

function [value, value_p, value_pp] = floquetFourierEval(fit, theta)
    % FLOQUETFOURIEREVAL Evaluate a Fourier fit and its theta-derivatives.
    %   [value, value_p, value_pp] = phaseFreeSupport.floquetFourierEval(fit,
    %   theta) evaluates the a0/A/B trigonometric fit of
    %   phaseFreeSupport.floquetBasis at the 1-by-k unwrapped phases theta and
    %   returns m-by-k values and first and second derivatives. Stand-in for
    %   phaseFreeSupport.fourierEval until the shared core is merged.
    %   Implements eq:pfe-fourier-derivatives
    %   (docs/derivations/phase_free_homotopy_euclidean.tex).
    arguments
        fit (1, 1) struct
        theta (1, :) double
    end
    k = (1:size(fit.A, 2))';
    w = 2 * pi / fit.period;
    phase = w * k * theta;
    c = cos(phase);
    s = sin(phase);
    value = fit.a0 + fit.A * c + fit.B * s;
    if nargout > 1
        value_p = w * ((fit.B .* k') * c - (fit.A .* k') * s);
        value_pp = -w^2 * ((fit.A .* (k').^2) * c + (fit.B .* (k').^2) * s);
    end
end
