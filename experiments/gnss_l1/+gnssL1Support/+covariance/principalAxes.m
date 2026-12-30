% Copyright (c) 2026 Andrew Binder

function principal = principalAxes(covariance_m2)
    % PRINCIPALAXES 1-sigma semi-axes of each fix and its tilt off the Earth line.
    %   principal = gnssL1Support.covariance.principalAxes(covariance_m2) takes
    %   each 3x3 position covariance P apart: its eigenvalues are the squared
    %   lengths of the 1-sigma ellipsoid's semi-axes, and the eigenvector of
    %   the largest is the major axis. From L1 the Earth lies along -x of the
    %   rotating axes (L1 is on the x axis between Earth and the Moon), so
    %   the major axis's tilt is its angle to the x axis, folded into 0 to 90
    %   deg because an axis has no sign.
    %
    %   Args:
    %     covariance_m2: 3-by-3-by-T covariances in the Earth-Moon rotating
    %       axes [m^2] (gnssL1Support.link.positionCovariance), NaN where
    %       there is no fix.
    %
    %   Returns:
    %     principal: struct with
    %       semi_axes_m      3-by-T semi-axes, largest first [m]
    %       major_axis       3-by-T unit major axis in rotating axes
    %       major_angle_deg  1-by-T angle between the major axis and the
    %                        Earth line [deg]
    %     each NaN where covariance_m2 is NaN.
    arguments
        covariance_m2 (3, 3, :) double
    end

    TO_EARTH = [-1; 0; 0];

    sample_count = size(covariance_m2, 3);
    principal.semi_axes_m = nan(3, sample_count);
    principal.major_axis = nan(3, sample_count);
    principal.major_angle_deg = nan(1, sample_count);

    for t = find(squeeze(~isnan(covariance_m2(1, 1, :))).')
        [vectors, values] = eig(covariance_m2(:, :, t), 'vector');
        [values, order] = sort(values, 'descend');
        principal.semi_axes_m(:, t) = sqrt(values);
        principal.major_axis(:, t) = vectors(:, order(1));
        cos_angle = abs(principal.major_axis(:, t).' * TO_EARTH);
        principal.major_angle_deg(t) = acosd(min(1, cos_angle));
    end
end
