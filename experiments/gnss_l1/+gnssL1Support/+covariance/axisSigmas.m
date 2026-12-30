% Copyright (c) 2026 Andrew Binder

function sigma_m = axisSigmas(covariance_m2)
    % AXISSIGMAS The 1-sigma error along each axis, sqrt of P's diagonal.
    %   sigma_m = gnssL1Support.covariance.axisSigmas(covariance_m2) reads
    %   sqrt(P_xx), sqrt(P_yy), sqrt(P_zz) of each sample: the spread of
    %   the fix along each rotating axis alone, whatever its tilt.
    %
    %   Args:
    %     covariance_m2: 3-by-3-by-T covariances [m^2], NaN where no fix.
    %
    %   Returns:
    %     sigma_m: 3-by-T axis sigmas x, y, z [m], NaN where no fix.
    arguments
        covariance_m2 (3, 3, :) double
    end

    DIAGONAL = [1, 5, 9];   % linear indices of a 3x3's diagonal
    entries = reshape(covariance_m2, 9, []);
    sigma_m = sqrt(entries(DIAGONAL, :));
end
