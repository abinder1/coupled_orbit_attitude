% Copyright (c) 2026 Andrew Binder

function geometry = signalGeometry(receiver_km, satellites_km)
    % SIGNALGEOMETRY Range, transmit angle and Earth blocking of each signal path.
    %   geometry = gnssL1Support.link.signalGeometry(receiver_km, satellites_km)
    %   describes the straight line from every GNSS satellite to the receiver
    %   at every sample. receiver_km is 3-by-T and satellites_km 3-by-T-by-N
    %   (gnssL1Support.elements.propagate), both Earth-centered J2000 positions
    %   [km] at the same T samples. geometry holds T-by-N arrays:
    %     range_km           satellite-to-receiver distance [km]
    %     off_boresight_deg  angle at the satellite between its Earth-pointing
    %                        antenna boresight (toward Earth's center) and the
    %                        receiver [deg]
    %     earth_blocked      true where the line passes closer to Earth's
    %                        center than Earth's radius plus the mask height
    %                        (gnssL1Support.studySettings)
    %
    %   The mask height excludes signals that cross the ionosphere: it is
    %   the approximate top of the protonosphere, as in Peters et al. 2026
    %   (eq. 1, sec. 2.1) and the literature check of the GNSS L1 study.
    %   The test is on the segment, so a receiver on the satellite's own side
    %   of Earth is never blocked.
    arguments
        receiver_km (3, :) double {mustBeFinite}
        satellites_km (3, :, :) double {mustBeFinite}
    end

    settings = gnssL1Support.studySettings();

    sample_count = size(receiver_km, 2);
    if size(satellites_km, 2) ~= sample_count
        error('gnssL1:link:signalGeometry:SampleCount', ...
              'receiver_km has %d samples but satellites_km has %d.', ...
              sample_count, size(satellites_km, 2));
    end

    % Line of sight from each satellite to the receiver, 3-by-T-by-N.
    line_km = receiver_km - satellites_km;
    range_km = vecnorm(line_km, 2, 1);
    satellite_radius_km = vecnorm(satellites_km, 2, 1);

    % The boresight points from the satellite to Earth's center, -r_sat.
    cos_angle = -dot(satellites_km, line_km, 1) ./ ...
        (satellite_radius_km .* range_km);
    off_boresight_deg = acosd(min(max(cos_angle, -1), 1));

    % Closest point of the segment to Earth's center: s + u (r - s) with u
    % clamped to [0, 1], where u minimizes the distance along the line.
    along = -dot(satellites_km, line_km, 1) ./ range_km.^2;
    along = min(max(along, 0), 1);
    closest_km = vecnorm(satellites_km + along .* line_km, 2, 1);
    earth_blocked = closest_km < settings.earth_radius_km + settings.mask_height_km;

    % T-by-N arrays: one row per sample, one column per satellite.
    geometry.range_km = reshape(range_km, sample_count, []);
    geometry.off_boresight_deg = reshape(off_boresight_deg, sample_count, []);
    geometry.earth_blocked = reshape(earth_blocked, sample_count, []);
end
