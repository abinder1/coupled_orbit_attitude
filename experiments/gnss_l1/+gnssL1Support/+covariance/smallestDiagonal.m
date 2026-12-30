% Copyright (c) 2026 Andrew Binder

function bound = smallestDiagonal(covariance_m2, fraction)
    % SMALLESTDIAGONAL Smallest diagonal covariance that bounds a share of samples.
    %   bound = gnssL1Support.covariance.smallestDiagonal(covariance_m2,
    %   fraction) finds the diagonal R of least volume (least det R) whose
    %   1-sigma ellipsoid contains the 1-sigma ellipsoid of at least the
    %   given fraction of the sample covariances P_t
    %   (gnssL1Support.covariance.covers).
    %
    %   For a diagonal shape S, the least scale c for which c S covers at
    %   least k = ceil(fraction T) samples is the k-th smallest of the
    %   samples' gnssL1Support.covariance.largestRatio. That leaves the
    %   shape: fminsearch moves log diag(S) from the median diagonal of the
    %   samples to minimize log det(c S) = 3 log c + sum(log diag(S)).
    %
    %   Args:
    %     covariance_m2: 3-by-3-by-T sample covariances, all finite [m^2]
    %       (drop the samples with no fix first).
    %     fraction: share of the samples to cover, in (0, 1].
    %
    %   Returns:
    %     bound: struct with
    %       covariance_m2     3-by-3 diagonal R [m^2]
    %       sigma_m           3-by-1 square roots of its diagonal [m]
    %       covered_fraction  share of the samples R covers (at least
    %                         fraction)
    arguments
        covariance_m2 (3, 3, :) double {mustBeFinite}
        fraction (1, 1) double {mustBePositive, mustBeLessThanOrEqual(fraction, 1)}
    end

    % fminsearch settings: tight enough that the fitted sigmas settle to
    % well under 0.1 %, with room for the non-smooth order statistic.
    SEARCH_OPTIONS = optimset('MaxFunEvals', 4000, 'MaxIter', 4000, ...
                              'TolX', 1e-8, 'TolFun', 1e-10);

    sample_count = size(covariance_m2, 3);
    needed = ceil(fraction * sample_count);
    DIAGONAL = [1, 5, 9];   % linear indices of a 3x3's diagonal
    entries = reshape(covariance_m2, 9, sample_count);
    start_log_shape = log(median(entries(DIAGONAL, :), 2));

    log_volume = @(log_shape) logVolume(log_shape, covariance_m2, needed);
    log_shape = fminsearch(log_volume, start_log_shape, SEARCH_OPTIONS);

    shape = exp(log_shape);
    scale = coveringScale(shape, covariance_m2, needed);
    bound.covariance_m2 = diag(scale * shape);
    bound.sigma_m = sqrt(scale * shape);
    is_covered = gnssL1Support.covariance.covers(bound.covariance_m2, covariance_m2);
    bound.covered_fraction = mean(is_covered);
end

function value = logVolume(log_shape, covariance_m2, needed)
    % log det of the covering R for the shape exp(log_shape).
    value = 3 * log(coveringScale(exp(log_shape), covariance_m2, needed)) + ...
        sum(log_shape);
end

function scale = coveringScale(shape, covariance_m2, needed)
    % Least c such that c diag(shape) covers the needed number of samples.
    ratio = sort(gnssL1Support.covariance.largestRatio(diag(shape), covariance_m2));
    scale = ratio(needed);
end
