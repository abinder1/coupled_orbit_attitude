% Copyright (c) 2026 Andrew Binder

function fix = positionCovariance(receiver, satellites_km, is_trackable)
    % POSITIONCOVARIANCE 3x3 GNSS position covariance at L1 in rotating axes.
    %   fix = gnssL1Support.link.positionCovariance(receiver, satellites_km,
    %   is_trackable) gives, at each of T samples, the covariance of a
    %   single-epoch position fix from the trackable satellites:
    %     P = k sigma^2 (H' H)^-1,  H = [-u' 1] per satellite,
    %   upper-left 3x3, where u is the unit vector from the receiver to the
    %   satellite in the Earth-Moon rotating axes, sigma the pseudorange error
    %   and k the inflation below. The fourth column of H is one receiver
    %   clock term shared by every constellation.
    %
    %   Args:
    %     receiver: gnssL1Support.l1Receiver output; uses receiver_km
    %       (3-by-T, J2000 [km]) and rotating_axes (3-by-3-by-T).
    %     satellites_km: 3-by-T-by-N satellite positions, J2000 [km]
    %       (gnssL1Support.elements.propagate).
    %     is_trackable: T-by-N logical (gnssL1Support.link.trackable).
    %
    %   Returns:
    %     fix: struct with covariance_m2, 3-by-3-by-T [m^2] in rotating axes
    %       (x Earth to Moon, z orbit normal), NaN where fewer than four
    %       satellites are trackable (no fix); and satellite_count, T-by-1.
    %
    %   Assumptions (stated in the study's results):
    %     sigma = 10 m, 1 sigma (Winternitz et al. 2017 and 2019).
    %     k = 1 + (c sigma_GGTO / sigma)^2 = 1.0036: each constellation keeps
    %     its own system time, aligned by a broadcast offset whose correction
    %     error is about sigma_GGTO = 2.0 ns (Melman et al. 2025, sec. 5.3.1,
    %     eq. 5), added to each range in quadrature. A clock column per
    %     constellation would model it exactly; the factor shows it is small.
    arguments
        receiver (1, 1) struct
        satellites_km (3, :, :) double {mustBeFinite}
        is_trackable (:, :) logical
    end

    SIGMA_RANGE_M = 10;
    SIGMA_TIME_OFFSET_S = 2.0e-9;
    SPEED_OF_LIGHT_M_PER_S = 299792458;
    INFLATION = 1 + (SPEED_OF_LIGHT_M_PER_S * SIGMA_TIME_OFFSET_S / SIGMA_RANGE_M)^2;
    MINIMUM_SATELLITES = gnssL1Support.studySettings().fix_satellites;

    sample_count = size(receiver.receiver_km, 2);
    fix.covariance_m2 = nan(3, 3, sample_count);
    fix.satellite_count = sum(is_trackable, 2);

    for t = find(fix.satellite_count >= MINIMUM_SATELLITES).'
        % Unit lines of sight to the trackable satellites, rotating axes.
        line_km = squeeze(satellites_km(:, t, is_trackable(t, :))) - ...
            receiver.receiver_km(:, t);
        u = receiver.rotating_axes(:, :, t).' * (line_km ./ vecnorm(line_km));

        % Least-squares covariance of [position; clock], keep the position;
        % averaging with the transpose removes rounding asymmetry.
        design = [-u.', ones(size(u, 2), 1)];
        state_covariance = INFLATION * SIGMA_RANGE_M^2 * ...
            ((design.' * design) \ eye(MINIMUM_SATELLITES));
        position = state_covariance(1:3, 1:3);
        fix.covariance_m2(:, :, t) = (position + position.') / 2;
    end
end
