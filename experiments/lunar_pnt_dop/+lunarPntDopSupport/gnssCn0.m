% Copyright (c) 2026 Andrew Binder

function [cn0_dbhz, off_deg, is_clear] = gnssCn0(sat_positions, earth, ...
                                                 user, system, pattern, gnss)
    % GNSSCN0 Carrier-to-noise density of GNSS signals received at a user.
    %   [cn0_dbhz, off_deg, is_clear] = ...
    %       lunarPntDopSupport.gnssCn0(sat_positions, earth, user, system, ...
    %       pattern, gnss) evaluates the L1 link budget
    %
    %       C/N0 = EIRP(theta) - 20 log10(4 pi d f / c) + G_rx - 10 log10(k T)
    %
    %   for nadir-pointing GNSS transmitters, with EIRP(theta) from
    %   lunarPntDopSupport.gnssEirp (-Inf beyond the pattern's last angle).
    %   Earth occultation uses lunarPntDopSupport.visibleSatellites with
    %   radius gnss.earth_radius_km.
    %
    %   sat_positions      3-by-N GNSS positions [km]
    %   earth              3-by-1 Earth centre (boresight target) [km]
    %   user               3-by-1 user position [km]
    %   system             one element of gnss.systems
    %   pattern            one element of gnss.patterns
    %   gnss               lunarPntDopSupport.gnssOptions()
    %   cn0_dbhz           1-by-N C/N0 [dB-Hz] (-Inf beyond the pattern)
    %   off_deg  1-by-N transmit off-boresight angle [deg]
    %   is_clear     1-by-N logical, line of sight misses the Earth
    %
    %   Free-space link budget (e.g. Misra & Enge, Ch. 10).
    arguments
        sat_positions (3, :) double
        earth (3, 1) double
        user (3, 1) double
        system (1, 1) struct
        pattern (1, 1) struct
        gnss (1, 1) struct
    end

    [is_clear, off_deg] = ...
        lunarPntDopSupport.visibleSatellites(sat_positions, user, earth, ...
                                             gnss.earth_radius_km, 180);

    eirp_dbw = lunarPntDopSupport.gnssEirp(system, pattern, gnss, off_deg);

    distance_m = 1000 * vecnorm(sat_positions - user);
    path_loss_db = 20 * log10(4 * pi * distance_m * system.frequency_hz / ...
                              gnss.speed_of_light);
    noise_db = 10 * log10(gnss.boltzmann * gnss.system_noise_k);
    cn0_dbhz = eirp_dbw - path_loss_db + gnss.rx_gain_dbi - noise_db;
end
