% Copyright (c) 2026 Andrew Binder

function settings = studySettings()
    % STUDYSETTINGS Fixed values of the GNSS study at Earth-Moon L1.
    %   settings = gnssL1Support.studySettings() returns the one definition
    %   of each value the visibility functions and check scripts share:
    %     earth_radius_km       WGS-84 equatorial radius [km]
    %     mask_height_km        ionosphere mask above Earth, Peters et al.
    %                           2026, sec. 2.1 [km]
    %     body_cut_deg          largest usable off-boresight angle, Peters
    %                           et al. 2026, sec. 2.1 [deg]
    %     threshold_dbhz        tracking threshold, Parker et al. 2026,
    %                           sec. 3 [dB-Hz]
    %     receive_gain_dbi      Earth-pointed antenna of this study, as
    %                           realized gain [dBi]
    %     system_temperature_k  LuGRE flight hardware at L1, Parker et al.
    %                           2026, Table 4 [K]
    %     fix_satellites        fewest trackable satellites for a position
    %                           fix: three axes and one clock
    %   gnssL1Support.link.carrierToNoise explains the receiver values.
    settings = struct('earth_radius_km', 6378.137, ...
                      'mask_height_km', 1000, ...
                      'body_cut_deg', 80, ...
                      'threshold_dbhz', 23, ...
                      'receive_gain_dbi', 14, ...
                      'system_temperature_k', 182, ...
                      'fix_satellites', 4);
end
