% Copyright (c) 2026 Andrew Binder

function is_covered = covers(bound_m2, covariance_m2)
    % COVERS Whether a constant covariance bounds each sample covariance.
    %   is_covered = gnssL1Support.covariance.covers(bound_m2, covariance_m2)
    %   is true for each sample P whose 1-sigma ellipsoid lies inside the
    %   1-sigma ellipsoid of the bound R, that is R - P is positive
    %   semidefinite (Loewner order R >= P): then every direction's
    %   variance under R is at least that under P. For R positive definite
    %   this holds exactly when gnssL1Support.covariance.largestRatio(R, P)
    %   is at most 1, the scale-free form used here.
    %
    %   Args:
    %     bound_m2: 3-by-3 symmetric positive definite bound R [m^2].
    %     covariance_m2: 3-by-3-by-T sample covariances, all finite [m^2].
    %
    %   Returns:
    %     is_covered: 1-by-T logical.
    arguments
        bound_m2 (3, 3) double {mustBeFinite}
        covariance_m2 (3, 3, :) double {mustBeFinite}
    end

    % A sample exactly on the bound's surface gives 1 to rounding; a few
    % thousand eps of slack keeps it covered.
    RATIO_SLACK = 1e-12;

    ratio = gnssL1Support.covariance.largestRatio(bound_m2, covariance_m2);
    is_covered = ratio <= 1 + RATIO_SLACK;
end
