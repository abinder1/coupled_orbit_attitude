% Copyright (c) 2026 Andrew Binder

function eirp_dbw = gnssEirp(system, pattern, gnss, off_boresight_deg)
    % GNSSEIRP Effective isotropic radiated power of a GNSS transmitter.
    %   eirp_dbw = lunarPntDopSupport.gnssEirp(system, pattern, gnss, ...
    %   off_boresight_deg) returns
    %
    %       EIRP(theta) = MRTP + [G_b,peak - G_b(23.5 deg)]
    %                     + [G(theta - delta) - G_peak]
    %
    %   where G is the chosen pattern and G_b the baseline one: the baseline
    %   pattern radiates exactly the SSV minimum (MRTP) at the system's
    %   reference angle, and every pattern shares that peak EIRP.
    %   delta = reference angle - 23.5 deg shifts the GPS pattern to the
    %   other systems. Beyond the pattern's last angle (90 deg) there is no
    %   signal (-Inf). Anchoring and shift are this study's assumptions
    %   (see gnssOptions).
    %
    %   system             one element of gnss.systems
    %   pattern            one element of gnss.patterns
    %   gnss               lunarPntDopSupport.gnssOptions()
    %   off_boresight_deg  1-by-N transmit off-boresight angles [deg]; for
    %                      a system with per-satellite reference angles N
    %                      is its satellite count
    %   eirp_dbw           1-by-N EIRP [dBW]
    arguments
        system (1, 1) struct
        pattern (1, 1) struct
        gnss (1, 1) struct
        off_boresight_deg (1, :) double
    end

    base = gnss.patterns(gnss.baseline_pattern);
    anchor_db = max(base.gain_dbi) - interp1(base.angle_deg, base.gain_dbi, ...
                                             gnss.gps_reference_deg);
    shift_deg = system.reference_deg(:)' - gnss.gps_reference_deg;
    angle_deg = max(off_boresight_deg - shift_deg, 0);
    gain_db = pattern.gain_dbi - max(pattern.gain_dbi);
    relative_db = interp1(pattern.angle_deg, gain_db, angle_deg, 'linear', -Inf);
    eirp_dbw = system.mrtp_dbw + anchor_db + relative_db;
end
