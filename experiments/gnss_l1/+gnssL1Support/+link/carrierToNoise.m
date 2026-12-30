% Copyright (c) 2026 Andrew Binder

function cn0_dbhz = carrierToNoise(range_km, eirp_dbw)
    % CARRIERTONOISE Received C/N0 of an L1 signal at the L1-point receiver.
    %   cn0_dbhz = gnssL1Support.link.carrierToNoise(range_km, eirp_dbw) applies
    %   the link budget of Parker et al. 2026 (LuGRE flight results, sec.
    %   5.1.2):
    %     C/N0 = EIRP - 20 log10(4 pi d / lambda_L1) + G_R - 10 log10(k T_sys)
    %   range_km is the satellite-to-receiver distance d [km] and eirp_dbw
    %   the transmitted EIRP toward the receiver [dBW], arrays of one size.
    %   cn0_dbhz has their size [dB-Hz].
    %
    %   Receiver values (gnssL1Support.studySettings): G_R, the gain of the
    %   Earth-pointed antenna chosen for this study, taken as realized gain
    %   with polarization and mismatch losses inside it, as LuGRE's measured
    %   gain is (Parker et al. 2026, Table 4); held constant because every
    %   GNSS satellite lies within about 7.4 deg of the Earth line seen from
    %   L1, inside the beam (Peters et al. 2026, sec. 2.3, also use a
    %   constant gain). T_sys is LuGRE's flight hardware at L1 (Parker et
    %   al. 2026, Table 4), with no separate implementation loss (same
    %   table; Peters et al. 2026, whose transmit powers this study uses,
    %   assume 175 K and no losses). The
    %   pre-flight values of Parker et al. 2022 (295 K, 3 dB polarization
    %   and 0.9 dB implementation loss) are 6 dB worse than this measured
    %   hardware, and MMS flight data fit 132 K (Winternitz et al. 2019).
    arguments
        range_km double {mustBePositive}
        eirp_dbw double
    end

    L1_FREQUENCY_HZ = 1575.42e6;
    SPEED_OF_LIGHT_M_S = 299792458;
    BOLTZMANN_J_K = 1.380649e-23;
    METERS_PER_KM = 1000;
    settings = gnssL1Support.studySettings();

    wavelength_m = SPEED_OF_LIGHT_M_S / L1_FREQUENCY_HZ;
    path_loss_db = 20 * log10(4 * pi * range_km * METERS_PER_KM / wavelength_m);
    noise_density_dbw_hz = 10 * log10(BOLTZMANN_J_K * ...
                                      settings.system_temperature_k);

    cn0_dbhz = eirp_dbw - path_loss_db + settings.receive_gain_dbi - ...
        noise_density_dbw_hz;
end
