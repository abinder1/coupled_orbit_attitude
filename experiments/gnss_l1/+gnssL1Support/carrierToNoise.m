% Copyright (c) 2026 Andrew Binder

function cn0_dbhz = carrierToNoise(range_km, eirp_dbw)
    % CARRIERTONOISE Received C/N0 of an L1 signal at the L1-point receiver.
    %   cn0_dbhz = gnssL1Support.carrierToNoise(range_km, eirp_dbw) applies
    %   the link budget of Parker et al. 2022 (LuGRE, sec. "Expected
    %   performance", Table 5):
    %     C/N0 = EIRP - 20 log10(4 pi d / lambda_L1) + G_R - L_pol
    %            - 10 log10(k T_sys) - R_loss
    %   range_km is the satellite-to-receiver distance d [km] and eirp_dbw
    %   the transmitted EIRP toward the receiver [dBW], arrays of one size.
    %   cn0_dbhz has their size [dB-Hz].
    %
    %   Receiver values: G_R = 14 dBi, the Earth-pointed antenna chosen for
    %   this study, held constant because every GNSS satellite lies within
    %   about 7.4 deg of the Earth line seen from L1, inside the beam (Peters
    %   et al. 2026, sec. 2.3, also use a constant gain). T_sys = 295 K,
    %   L_pol = 3 dB and R_loss = 0.9 dB are LuGRE's (Parker et al. 2022,
    %   Table 5), the receiver for which the 23 dB-Hz threshold was set.
    arguments
        range_km double {mustBePositive}
        eirp_dbw double
    end

    L1_FREQUENCY_HZ = 1575.42e6;
    SPEED_OF_LIGHT_M_S = 299792458;
    BOLTZMANN_J_K = 1.380649e-23;
    RECEIVE_GAIN_DBI = 14;            % Earth-pointed antenna of this study
    SYSTEM_TEMPERATURE_K = 295;       % Parker et al. 2022, Table 5
    POLARIZATION_LOSS_DB = 3;         % Parker et al. 2022, Table 5
    IMPLEMENTATION_LOSS_DB = 0.9;     % Parker et al. 2022, Table 5
    METERS_PER_KM = 1000;

    wavelength_m = SPEED_OF_LIGHT_M_S / L1_FREQUENCY_HZ;
    path_loss_db = 20 * log10(4 * pi * range_km * METERS_PER_KM / wavelength_m);
    noise_density_dbw_hz = 10 * log10(BOLTZMANN_J_K * SYSTEM_TEMPERATURE_K);

    cn0_dbhz = eirp_dbw - path_loss_db + RECEIVE_GAIN_DBI - ...
        POLARIZATION_LOSS_DB - noise_density_dbw_hz - IMPLEMENTATION_LOSS_DB;
end
