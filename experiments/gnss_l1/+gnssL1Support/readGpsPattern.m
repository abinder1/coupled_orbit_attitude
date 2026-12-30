% Copyright (c) 2026 Andrew Binder

function [pattern, raw] = readGpsPattern(csv_path)
    % READGPSPATTERN GPS III L1 transmit directivity against off-boresight angle.
    %   pattern = gnssL1Support.readGpsPattern(csv_path) reads the L1 RHCP
    %   directivity of GPS III SVN 79 (data/gnss_l1/gps_iii_svn79_l1_directivity.csv,
    %   transcribed from the manufacturer's table; data/gnss_l1/README.md)
    %   and averages it over azimuth.
    %
    %   The file is directivity [dBi] on a grid of theta -90 to 90 deg (2 deg
    %   steps) by phi 0 to 350 deg (10 deg steps). Theta -t at phi equals
    %   theta t at phi + 180 deg, so the rows theta >= 0 with all phi cover
    %   every direction once. The satellite's yaw is not modeled, so the mean
    %   of the linear power over azimuth stands in for every azimuth (as the
    %   averaged patterns of Winkler et al. 2017, fig. 3). pattern holds
    %     off_boresight_deg  1-by-46 angles 0 to 90 deg [deg]
    %     gain_dbi           1-by-46 azimuth-mean directivity [dBi]
    %   and raw, for plots, holds the grid it was averaged from:
    %     off_boresight_deg  1-by-46 angles [deg]
    %     phi_deg            1-by-36 azimuths [deg]
    %     directivity_dbi    46-by-36 directivity [dBi]
    arguments
        csv_path (1, 1) string {mustBeFile}
    end

    grid = readmatrix(csv_path);   % header row skipped; column 1 is theta
    theta_deg = grid(:, 1);
    directivity_dbi = grid(theta_deg >= 0, 2:end);

    % Average power over azimuth (columns), then back to dBi.
    mean_power = mean(10.^(directivity_dbi / 10), 2);
    pattern.off_boresight_deg = theta_deg(theta_deg >= 0).';
    pattern.gain_dbi = 10 * log10(mean_power).';
    raw.off_boresight_deg = pattern.off_boresight_deg;
    raw.phi_deg = 0:10:350;
    raw.directivity_dbi = directivity_dbi;
end
