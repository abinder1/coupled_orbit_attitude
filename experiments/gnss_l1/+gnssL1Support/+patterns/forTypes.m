% Copyright (c) 2026 Andrew Binder

function patterns = forTypes(grap_folder, gps_csv_path)
    % FORTYPES EIRP against off-boresight angle for each transmitter type.
    %   patterns = gnssL1Support.patterns.forTypes(grap_folder, gps_csv_path)
    %   returns one field per type of gnssL1Support.patterns.transmitterTypes, each
    %   with off_boresight_deg [deg], eirp_dbw, the EIRP of the tracked L1
    %   signal [dBW] (the patterns argument of gnssL1Support.link.trackable),
    %   and power_text, a short label of the power behind that EIRP (such as
    %   "transmit power 11.9 dBW") for figure legends.
    %
    %   Galileo: the GRAP mean E1-BC EIRP (gnssL1Support.patterns.readGalileo)
    %   minus 3 dB, as only the pilot E1-C is tracked (Peters et al. 2026,
    %   sec. 2.2).
    %
    %   Every other type uses the GPS III SVN 79 L1 directivity
    %   (gnssL1Support.patterns.readGps) plus a transmit power P_t:
    %     GPS III 11.9 dBW and GLONASS L1 7.1 dBW: Peters et al. 2026,
    %     Table 3. GPS IIR, IIR-M and IIF get the GPS III power too: Peters
    %     fitted each block's power (12.6, 12.9, 12.6 dBW) to that block's
    %     own pattern, so with one pattern for all, one power keeps the
    %     EIRP consistent with it.
    %     GLONASS: the pattern widened by 2.5 deg, the gap between the main
    %     beamwidths of GLONASS L1 (26 deg) and GPS L1 (23.5 deg), so its
    %     gain at angle theta is the GPS III gain at theta - 2.5 deg
    %     (Peters et al. 2026, eqs. 3 and 4, Table 3).
    %     BeiDou B1I: the GPS III power lowered by the gap between the
    %     minimum received powers, -163 dBW for B1I (Peters et al. 2026,
    %     sec. 2.2) and -158.5 dBW for GPS L1 C/A (GPS SPS Performance
    %     Standard, 5th ed., p. 19): 7.4 dBW.
    %   Assumption: no pattern for GPS IIR, IIR-M or IIF, GLONASS or BeiDou
    %   was available to this study, so all use the GPS III pattern
    %   (GLONASS widened), and side-lobe C/N0 for these types is uncertain
    %   by several dB; BeiDou GEO and IGSO satellites get the MEO power.
    arguments
        grap_folder (1, 1) string
        gps_csv_path (1, 1) string
    end

    PILOT_SHARE_DB = -3;   % E1-C carries half the E1 power
    GLONASS_WIDENING_DEG = 26 - 23.5;   % main beamwidths, GLONASS less GPS
    GPS_III_POWER_DBW = 11.9;
    BEIDOU_B1I_MINIMUM_DBW = -163;
    GPS_L1CA_MINIMUM_DBW = -158.5;
    POWERS_DBW = struct('gps_iir', GPS_III_POWER_DBW, ...
                        'gps_iirm', GPS_III_POWER_DBW, ...
                        'gps_iif', GPS_III_POWER_DBW, ...
                        'gps_iii', GPS_III_POWER_DBW, 'glonass', 7.1, ...
                        'beidou', GPS_III_POWER_DBW + BEIDOU_B1I_MINIMUM_DBW - ...
                        GPS_L1CA_MINIMUM_DBW);

    % Types on the GPS III pattern: its gain plus each type's power.
    gps_iii = gnssL1Support.patterns.readGps(gps_csv_path);
    for type = string(fieldnames(POWERS_DBW)).'
        patterns.(type).off_boresight_deg = gps_iii.off_boresight_deg;
        patterns.(type).eirp_dbw = gps_iii.gain_dbi + POWERS_DBW.(type);
        patterns.(type).power_text = sprintf("transmit power %.1f dBW", ...
                                             POWERS_DBW.(type));
    end

    % GLONASS: the GPS III gain looked up 2.5 deg nearer boresight. The
    % pattern is symmetric through boresight, so angles under 2.5 deg read
    % it on the far side (the absolute value).
    shifted_deg = abs(gps_iii.off_boresight_deg - GLONASS_WIDENING_DEG);
    patterns.glonass.eirp_dbw = interp1(gps_iii.off_boresight_deg, gps_iii.gain_dbi, ...
                                        shifted_deg) + POWERS_DBW.glonass;
    glonass_format = "transmit power %.1f dBW, widened %.1f deg";
    patterns.glonass.power_text = sprintf(glonass_format, POWERS_DBW.glonass, ...
                                          GLONASS_WIDENING_DEG);

    % Galileo publishes EIRP directly.
    galileo = gnssL1Support.patterns.readGalileo(grap_folder);
    patterns.galileo.off_boresight_deg = galileo.off_boresight_deg;
    patterns.galileo.eirp_dbw = galileo.eirp_dbw + PILOT_SHARE_DB;
    % A minus sign (U+2212), not a hyphen, since the label is printed.
    galileo_text = sprintf("GRAP EIRP %g dB", PILOT_SHARE_DB);
    patterns.galileo.power_text = replace(galileo_text, "-", char(8722));
end
