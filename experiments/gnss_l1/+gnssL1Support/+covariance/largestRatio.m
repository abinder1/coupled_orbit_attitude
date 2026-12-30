% Copyright (c) 2026 Andrew Binder

function ratio = largestRatio(shape_m2, covariance_m2)
    % LARGESTRATIO Least scale of a shape whose ellipsoid holds each sample's.
    %   ratio = gnssL1Support.covariance.largestRatio(shape_m2, covariance_m2)
    %   is, for each sample P, the largest eigenvalue of L^-1 P L^-T, where
    %   S = L L' is the Cholesky factor of the shape. c S - P is positive
    %   semidefinite (c S covers P, gnssL1Support.covariance.covers) exactly
    %   when c is at least this value, so it is the least scale of S that
    %   holds P.
    %
    %   Args:
    %     shape_m2: 3-by-3 symmetric positive definite shape S [m^2].
    %     covariance_m2: 3-by-3-by-T sample covariances, all finite [m^2].
    %
    %   Returns:
    %     ratio: 1-by-T, dimensionless.
    arguments
        shape_m2 (3, 3) double {mustBeFinite}
        covariance_m2 (3, 3, :) double {mustBeFinite}
    end

    % Whiten every sample by the shape; symmetrize away rounding.
    whitening = inv(chol(shape_m2, 'lower'));
    whitened = pagemtimes(pagemtimes(whitening, covariance_m2), whitening.');
    whitened = (whitened + pagetranspose(whitened)) / 2;
    ratio = reshape(max(pageeig(whitened), [], 1), 1, []);
end
