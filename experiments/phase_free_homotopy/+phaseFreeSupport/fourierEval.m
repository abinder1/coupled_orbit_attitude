% Copyright (c) 2026 Andrew Binder

function [value, d1, d2] = fourierEval(fit, theta)
    % FOURIEREVAL Evaluate a Fourier fit and its first two phase derivatives.
    %   [value, d1, d2] = phaseFreeSupport.fourierEval(fit, theta) evaluates
    %   the series of phaseFreeSupport.fourierFit at the 1-by-k unwrapped
    %   phase theta (no wrapping needed) and returns m-by-k values and their
    %   first and second theta-derivatives.
    %   Implements eq:pfe-fourier and eq:pfe-fourier-derivatives
    %   (docs/derivations/phase_free_homotopy_euclidean.tex).
    arguments
        fit (1, 1) struct
        theta (1, :) double {mustBeReal, mustBeFinite}
    end

    harmonics = size(fit.A, 2);
    frequency = 2 * pi / fit.period;
    k = (1:harmonics)';
    phase = frequency * k * theta;
    c = cos(phase);
    s = sin(phase);
    value = fit.a0 + fit.A * c + fit.B * s;
    if nargout > 1
        d1 = frequency * ((fit.B .* k') * c - (fit.A .* k') * s);
    end
    if nargout > 2
        d2 = -frequency^2 * ((fit.A .* (k').^2) * c + (fit.B .* (k').^2) * s);
    end
end
