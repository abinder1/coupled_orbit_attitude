% Copyright (c) 2026 Andrew Binder

% Multi-GNSS link-budget check at Earth-Moon L1. Replaces the sharp GPS
% transmit cutoffs of lunarPntDopCheck.m with a C/N0 test: GPS, GLONASS,
% Galileo, BDS and QZSS (ICG SSV booklet constellations and minimum
% transmit power), GPS IIR/IIR-M L1 gain patterns (Marquis 2015 slides),
% and a swept tracking threshold. Settings and sources are in
% lunarPntDopSupport.dopOptions (geometry, lunar constellations) and
% lunarPntDopSupport.gnssOptions (GNSS, link budget). Tables, figures,
% gnss_report.md and gnss_result.mat go to runs/lunar_pnt_dop/<timestamp>/.
clear;
clc;
close('all');

experiment_folder = fileparts(mfilename('fullpath'));
addpath(experiment_folder);
options = lunarPntDopSupport.dopOptions();
options.plot_modes = struct('gnss_cn0', 'save', 'gnss_availability', 'save', ...
                            'gnss_dop', 'save');
gnss = lunarPntDopSupport.gnssOptions();
if ~isfolder(options.output_folder)
    mkdir(options.output_folder);
end

% Link-budget anchor check: GPS at its MRTP over the SSV worst-case GEO limb
% distance (Annex C, eq. for L_fs; apogee altitude 20,181.8 km, GEO 36,000 km)
% returns the SSV minimum received power, -184 dBW.
r_limb_m = 1000 * (sqrt(26559.8^2 - 6378^2) + sqrt((6378 + 36000)^2 - 6378^2));
gps = gnss.systems(1);
wavelength_m = gnss.speed_of_light / gps.frequency_hz;
received_dbw = gps.mrtp_dbw - 20 * log10(4 * pi * r_limb_m / wavelength_m);
fprintf('GPS anchor check: %.2f dBW at the GEO limb (SSV minimum -184 dBW)\n', ...
        received_dbw);

n_epochs = floor(options.duration_s / options.sample_step_s) + 1;
fprintf('Sampling %d epochs...\n', n_epochs);
result = lunarPntDopSupport.runGnssCheck(options, gnss);
save(fullfile(options.output_folder, 'gnss_result.mat'), 'result', 'options', '-v7.3');
tables = lunarPntDopSupport.writeGnssReport(result, options);
lunarPntDopSupport.plotGnss(result, options);
fprintf('Wrote %s\n', options.output_folder);
