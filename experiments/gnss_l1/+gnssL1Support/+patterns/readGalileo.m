% Copyright (c) 2026 Andrew Binder

function [pattern, raw] = readGalileo(grap_folder)
    % READGALILEO Galileo E1 transmit EIRP against off-boresight angle.
    %   pattern = gnssL1Support.patterns.readGalileo(grap_folder) reads the mean
    %   E1-BC EIRP sheet of the Galileo Reference Antenna Pattern (GRAP,
    %   European Union, issue 1.0, May 2024; file GRAP_File_E1_.xlsx of the
    %   annex GRAP_metadata.zip, gsc-europa.eu) in grap_folder and averages it
    %   over azimuth. The GRAP's terms of use forbid altering the data and
    %   allow passing it on only with those terms attached in full, so the
    %   files stay outside the repository (data/gnss_l1/README.md says where
    %   to get them).
    %
    %   The sheet is EIRP [dBW] on a grid of co-elevation (off-boresight
    %   angle) 0 to 90 deg by azimuth 0 to 360 deg, both in 1 deg steps. The
    %   satellite's yaw about its boresight is not modeled, so the azimuth
    %   average stands in for every azimuth: the mean of the linear power, the
    %   power a receiver sees on average over yaw (as the averaged patterns of
    %   Winkler et al. 2017, fig. 3). pattern holds
    %     off_boresight_deg  1-by-91 angles [deg]
    %     eirp_dbw           1-by-91 E1-BC EIRP, data plus pilot [dBW]
    %   and raw, for plots, holds the grid it was averaged from:
    %     off_boresight_deg  1-by-91 angles [deg]
    %     azimuth_deg        1-by-360 azimuths [deg]
    %     eirp_dbw           360-by-91 E1-BC EIRP [dBW]
    arguments
        grap_folder (1, 1) string
    end

    GRAP_FILE = 'GRAP_File_E1_.xlsx';
    MEAN_SHEET = 'GRAP_EIRP_dBW_E1__';  % the other sheets are the 2-sigma bounds
    ANGLE_RANGE = 'C2:CO2';      % co-elevation 0 to 90 deg
    EIRP_RANGE = 'C3:CO362';     % azimuth 0 to 359 deg; row 363 repeats 0 deg

    path = fullfile(grap_folder, GRAP_FILE);
    if ~isfile(path)
        error('gnssL1:patterns:readGalileo:NoFile', ...
              'No %s in %s: see data/gnss_l1/README.md.', GRAP_FILE, grap_folder);
    end

    angles_deg = readmatrix(path, 'Sheet', MEAN_SHEET, 'Range', ANGLE_RANGE);
    eirp_grid_dbw = readmatrix(path, 'Sheet', MEAN_SHEET, 'Range', EIRP_RANGE);

    % Average power over azimuth (rows).
    pattern.off_boresight_deg = angles_deg;
    pattern.eirp_dbw = gnssL1Support.patterns.meanPowerDb(eirp_grid_dbw, 1);
    raw.off_boresight_deg = angles_deg;
    raw.azimuth_deg = 0:359;
    raw.eirp_dbw = eirp_grid_dbw;
end
