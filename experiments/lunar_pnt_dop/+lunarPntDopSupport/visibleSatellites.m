% Copyright (c) 2026 Andrew Binder

function [visible, off_deg, half_deg] = visibleSatellites(sat_positions, user, ...
                                                          body_center, body_radius, ...
                                                          cutoff_deg, options)
    % VISIBLESATELLITES Occultation and transmit-beam visibility of satellites.
    %   [visible, off_deg, half_deg] = ...
    %       lunarPntDopSupport.visibleSatellites(sat_positions, user, ...
    %       body_center, body_radius, cutoff_deg) marks satellite k visible
    %   when the straight line from it to the user misses the occulting
    %   sphere (center body_center, radius body_radius) AND the user lies
    %   within the transmit cutoff, measured from a boresight that points
    %   at body_center (a nadir-pointing antenna).
    %
    %   sat_positions  3-by-N satellite positions [km]
    %   user           3-by-1 user position [km]
    %   body_center    3-by-1 center of the occulting / boresight body [km]
    %   body_radius    occulting radius, including any grazing margin [km]
    %   cutoff_deg     largest off-boresight angle that still closes the
    %                  link [deg]. With relative_to_disk = true it is added
    %                  to the instantaneous half-angle of the body's disk
    %                  seen from each satellite (beam shaped to the disk).
    %
    %   visible              1-by-N logical
    %   off_deg              1-by-N angle between boresight and user [deg]
    %   half_deg             1-by-N half-angle of the body disk [deg]
    arguments
        sat_positions (3, :) double
        user (3, 1) double
        body_center (3, 1) double
        body_radius (1, 1) double {mustBePositive}
        cutoff_deg (1, 1) double {mustBeNonnegative}
        options.relative_to_disk (1, 1) logical = false
    end

    to_body = body_center - sat_positions;
    to_user = user - sat_positions;
    body_distance = vecnorm(to_body);
    user_distance = vecnorm(to_user);

    % Off-boresight angle at the satellite, and the body's disk half-angle.
    cos_angle = sum(to_body .* to_user, 1) ./ (body_distance .* user_distance);
    off_deg = acosd(min(max(cos_angle, -1), 1));
    half_deg = asind(min(body_radius ./ body_distance, 1));

    % Occultation: closest approach of the satellite-to-user segment to the
    % body center.
    fraction = min(max(sum(to_body .* to_user, 1) ./ user_distance.^2, 0), 1);
    closest = sat_positions + fraction .* to_user - body_center;
    clear_of_body = vecnorm(closest) > body_radius;

    limit = cutoff_deg;
    if options.relative_to_disk
        limit = half_deg + cutoff_deg;
    end
    visible = clear_of_body & off_deg <= limit;
end
