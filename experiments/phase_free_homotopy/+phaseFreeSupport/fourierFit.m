% Copyright (c) 2026 Andrew Binder

function fit = fourierFit(samples, period)
    % FOURIERFIT Trigonometric interpolant of equally spaced periodic samples.
    %   fit = phaseFreeSupport.fourierFit(samples, period) fits the m-by-N
    %   samples, taken at theta = (0:N-1) * period / N, by the truncated
    %   Fourier series a0 + sum_k (A_k cos k phi + B_k sin k phi), phi =
    %   2 pi theta / period, with K = ceil(N / 2) - 1 harmonics (the Nyquist
    %   term is dropped). fit has fields a0 (m-by-1), A and B (m-by-K) and
    %   period. Evaluate it with phaseFreeSupport.fourierEval.
    %   Implements eq:pfe-fourier
    %   (docs/derivations/phase_free_homotopy_euclidean.tex).
    arguments
        samples (:, :) double {mustBeReal, mustBeFinite, mustBeNonempty}
        period (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
    end

    count = size(samples, 2);
    if count < 3
        error('phaseFreeSupport:fourierFit:TooFewSamples', ...
              'At least three samples are needed.');
    end
    coefficients = fft(samples, [], 2) / count;
    harmonics = ceil(count / 2) - 1;
    fit.a0 = real(coefficients(:, 1));
    fit.A = 2 * real(coefficients(:, 2:harmonics + 1));
    fit.B = -2 * imag(coefficients(:, 2:harmonics + 1));
    fit.period = period;
end
