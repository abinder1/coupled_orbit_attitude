% Copyright (c) 2026 Andrew Binder

function gnss = gnssOptions()
    % GNSSOPTIONS Multi-GNSS constellations and L1 link budget, with sources.
    %   gnss = lunarPntDopSupport.gnssOptions() returns the five L1-band
    %   GNSS constellations of the ICG space-service-volume (SSV) booklet,
    %   their minimum radiated transmit power, the transmit gain patterns,
    %   the receiver, and the C/N0 thresholds swept by runGnssCheck. Every
    %   number is sourced or marked ASSUMED; the citations are in
    %   docs/notes/lunar_pnt_sidelobe_sources.md and the report.
    %
    %   gnss.systems(s) has name, elements (Kepler set, Earth-centred
    %   inertial, J2000 equator, epoch 1 Jan 2016 12:00 UTC), frequency_hz,
    %   reference_deg (SSV reference off-boresight angle) and mrtp_dbw
    %   (minimum radiated transmit power at that angle).

    % Constellations: ICG, The Interoperable GNSS Space Service Volume, 2nd
    % ed. (UNOOSA ST/SPACE/75/Rev.1, 2021), Annex D, Tables D1-D5
    % (columns: a [m], e, i, RAAN, argument of perigee, mean anomaly [deg]).
    % NavIC (Table D6) transmits no L1 signal and is left out.
    gps = [repmat(26559800, 27, 1), zeros(27, 1), repmat(55, 27, 1), ...
           repelem([273.056; 333.056; 33.056; 93.056; 153.056; 213.056], ...
                   [4, 5, 4, 5, 4, 5]), zeros(27, 1), ...
           [11.676; 41.806; 161.786; 268.126; 66.356; 94.916; 173.336; ...
            204.376; 309.976; 111.876; 241.556; 339.666; 11.796; 135.226; ...
            167.356; 257.976; 282.676; 35.156; 197.046; 302.596; 333.686; ...
            66.066; 238.886; 334.016; 0.456; 105.206; 135.346]];
    glonass = [ ...
               25508200, 0.000397, 64.16, 201.81, 28.75, 295.76
               25505500, 0.001181, 64.64, 202.16, 229.92, 47.69
               25507000, 0.001152, 64.47, 202.24, 242.46, 349.96
               25509600, 0.000341, 64.49, 202.16, 229.04, 317.62
               25508200, 0.000593, 64.15, 201.75, 71.12, 71.67
               25505600, 0.000838, 64.14, 201.75, 134.53, 321.03
               25507100, 0.001027, 64.48, 202.28, 239.38, 172.44
               25509600, 0.00154, 64.48, 202.27, 282.44, 85.43
               25509000, 0.002309, 64.93, 322.43, 13.68, 322.87
               25506000, 0.001662, 65.73, 322.85, 160.86, 131.88
               25506000, 0.001846, 65.34, 322.22, 357.58, 250.24
               25509100, 0.003395, 64.93, 322.44, 167.5, 34.48
               25509000, 0.000449, 65.33, 322.18, 95.45, 60.38
               25505900, 0.001493, 65.71, 322.79, 163.14, 306.41
               25505700, 0.002211, 65.71, 322.78, 345.48, 85.17
               25509300, 0.001967, 64.91, 322.37, 149.58, 229.88
               25509600, 0.000831, 64.79, 82.98, 220.69, 132.36
               25507100, 0.001346, 65.06, 82.75, 338.33, 331.94
               25505300, 0.000102, 65.28, 83.61, 167.08, 95.28
               25508100, 0.00106, 65.29, 83.67, 344.69, 231.89
               25509600, 0.000685, 65, 82.79, 185.84, 348.48
               25507200, 0.002793, 65.19, 82.78, 356.75, 132.46
               25505600, 0.000142, 65.17, 82.74, 135.86, 306.03
               25508000, 0.000779, 65.18, 82.77, 84.59, 315.17];
    % Galileo and BDS MEO: Walker 24/3/1, eight satellites per plane 45 deg
    % apart (Tables D3, D4 list them explicitly; generated here).
    galileo_m0 = mod(107.1899147499 + 45 * (0:7)' + [0, 15, 30], 360);
    galileo_raan = repelem([326.60209225; 86.60209225; 206.60209225], 8);
    galileo = [repmat(29599801.224, 24, 1), repmat(1e-7, 24, 1), ...
               repmat(56, 24, 1), galileo_raan, zeros(24, 1), galileo_m0(:)];
    bds_m0 = mod(225.631 + 45 * (0:7)' + [0, 15, 30], 360);
    bds_meo = [repmat(27906137, 24, 1), repmat(0.003, 24, 1), repmat(55, 24, 1), ...
               repelem([0; 120; 240], 8), zeros(24, 1), bds_m0(:)];
    bds_geo_igso = [ ...
                    42164200, 0.003, 0, 0, 23.459, 336.229
                    42164200, 0.003, 0, 0, 54.082, 336.229
                    42164200, 0.003, 0, 0, 83.582, 336.229
                    42164200, 0.003, 55, 61.445, 0, 336.229
                    42164200, 0.003, 55, 301.445, 0, 96.229
                    42164200, 0.003, 55, 181.445, 0, 216.229];
    qzss = [ ...
            42164169.45, 0.075, 41, 135, 270, 23.58
            42164169.45, 0.075, 41, 295, 270, 214.58
            42164169.45, 0, 0, 0, 0, 47.58
            42164169.45, 0.075, 41, 35, 270, 114.58
            42164169.45, 0.075, 41, 210, 270, 299.58
            42164169.45, 0, 0, 0, 0, 11.08
            42164169.45, 0.008, 3, 320, 0, 145.58];

    % L1 transmit parameters: SSV booklet Annex C, Table C6 (reference
    % off-boresight angle = maximum beamwidth; MRTP from the inverse link
    % budget of the minimum received power at GEO). BDS MEO and GEO/IGSO
    % have separate rows and are kept as one system with two beams.
    l1 = 1575.42e6;
    names = {"GPS", "GLONASS", "Galileo", "BDS", "QZSS"};
    elements = {kepler(gps), kepler(glonass), kepler(galileo), ...
                kepler([bds_meo; bds_geo_igso]), kepler(qzss)};
    bds_reference_deg = [repmat(25, 24, 1); repmat(19, 6, 1)];
    gnss.systems = struct('name', names, 'elements', elements, ...
                          'frequency_hz', {l1, 1605.375e6, l1, l1, l1}, ...
                          'reference_deg', {23.5, 26, 20.5, bds_reference_deg, 22}, ...
                          'mrtp_dbw', {9.1, 14.1, 10.9, 9, 9.0});

    % Transmit gain patterns, L1 directivity [dBi] against off-boresight
    % angle, read off Marquis (2015), "The GPS Block IIR/IIR-M Antenna Panel
    % Pattern" (Lockheed Martin slides), slides 23-25 (azimuth-averaged roll
    % patterns, plot read-off about +-1-2 dB). "typical" is the middle of
    % the spread across the 36 azimuth cuts, "envelope" its upper edge.
    % Both are this study's reading (ASSUMED). The data end at 90 deg:
    % beyond it no signal is assumed.
    angles = [0, 5, 10, 13.8, 17, 20, 23, 23.5, 25, 28, 30, 35, 40, 44, 45, ...
              50, 53, 55, 60, 70, 80, 90];
    improved_typical = [14.7, 15.5, 16.3, 16, 12, 7, 1, 0, 0, 1, -4, -4, -4.5, ...
                        -5, -5, -5, -6, -7, -10, -15, -14, -21];
    improved_envelope = [14.7, 15.5, 16.3, 16, 13, 9, 2, 1, 2, 4, 4, 2, 1, 1, 1, ...
                         2, 2, 1, -3, -5, -8, -9];
    legacy_typical = [12.7, 14.5, 16.2, 15, 9, 0, -10, -10, -6, -1, -2, -3, -3, ...
                      -8, -7, -1, 0, 0, -6, -13, -17, -19];
    pattern_names = {"improved_typical", "improved_envelope", "legacy_typical"};
    labels = {"IIR-M panel, typical", "IIR-M panel, envelope", ...
              "IIR legacy panel, typical"};
    gnss.patterns = struct('name', pattern_names, 'label', labels, ...
                           'angle_deg', {angles, angles, angles}, ...
                           'gain_dbi', {improved_typical, improved_envelope, ...
                                        legacy_typical});
    gnss.baseline_pattern = 1;
    % Peak EIRP: each system's MRTP plus the drop from peak to the 23.5 deg
    % SSV angle of the baseline (IIR-M typical) pattern, 16.3 dB. Marquis
    % slide 25 gives 14-20 dB for IIR-M panels at 23 deg; the IIR legacy panel then
    % misses the SSV level at 23.5 deg, as Marquis slide 36 reports.
    % Other systems: the GPS pattern shifted in angle so its 23.5 deg point
    % falls on their reference angle (ASSUMED; Peters et al. 2026 shift
    % GPS patterns the same way for GLONASS and NavIC).
    gnss.gps_reference_deg = 23.5;

    % Receiver: Earth-pointing high-gain antenna, flat over the +-8 deg
    % that the GNSS orbits span at L1 (ASSUMED). Gain of the LuGRE antenna
    % (15.35 dBic, Sciacca et al. 2026); system noise temperature 175 K
    % (Peters et al. 2026). Other losses are not modelled: they trade
    % one-for-one with the swept threshold.
    gnss.rx_gain_dbi = 15.35;
    gnss.system_noise_k = 175;
    gnss.boltzmann = 1.380649e-23;
    gnss.speed_of_light = 299792458;

    % Acquisition/tracking thresholds [dB-Hz]: 15 (Peters et al. 2026,
    % weak-signal design; ICG SSV Table C9), 20 (SSV Table C9), 23 (Peters),
    % 26 (Sciacca et al. 2026, from LuGRE tracking near 24 dB-Hz).
    gnss.cn0_thresholds_dbhz = [15, 20, 23, 26];
end

function elements = kepler(rows)
    % Element struct (km, deg) from rows [a_m, e, i, raan, argp, m0].
    elements.a = rows(:, 1) / 1000;
    elements.e = rows(:, 2);
    elements.i_deg = rows(:, 3);
    elements.raan_deg = rows(:, 4);
    elements.argp_deg = rows(:, 5);
    elements.m0_deg = rows(:, 6);
end
