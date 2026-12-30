% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PatternsTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.patterns (experiments/gnss_l1): readGps,
    % readGalileo, meanPowerDb, transmitterTypes and forTypes. The Galileo
    % GRAP file stays outside the repository (data/gnss_l1/README.md); the
    % tests that need it are marked Incomplete, not failed, when
    % GNSS_PATTERNS_ROOT is not set.

    properties (Constant)
        % The manufacturer's table gives the mirrored entries separately,
        % each rounded to 0.01 dB, and some pairs differ by that one step.
        % Differences of decimals read as doubles carry about 1e-15 dB of
        % error, so 1e-9 dB of slack keeps a one-step pair inside.
        mirror_step_db = 0.01
        decimal_slack_db = 1e-9
        % Means of up to 360 powers and a log: rounding near 1e-14 dB for
        % values near 30 dB, so 1e-12 dB is rounding with margin.
        mean_tolerance_db = 1e-12

        % Power gaps of patterns.forTypes (Peters et al. 2026, Table 3; GPS
        % SPS PS 5th ed. p. 19), and the Galileo pilot share.
        beidou_minus_iii_db = -163 + 158.5
        glonass_minus_iii_db = 7.1 - 11.9
        pilot_share_db = -3
        % A few additions or a linear interpolation of dB values near 30:
        % rounding near 1e-14 dB.
        power_tolerance_db = 1e-12
    end

    methods (Test)

        function gpsTableIsMirrorSymmetric(tc)
            % Theta -t at phi is the same direction as theta t at phi + 180.
            grid = readmatrix(tc.gpsCsv());
            theta_deg = grid(:, 1);
            directivity_dbi = grid(:, 2:end);
            positive = directivity_dbi(theta_deg > 0, :);
            negative = flipud(directivity_dbi(theta_deg < 0, :));
            half_turn = circshift(negative, -18, 2);   % 18 steps of 10 deg
            tc.verifyEqual(positive, half_turn, ...
                           'AbsTol', tc.mirror_step_db + tc.decimal_slack_db);
        end

        function gpsMeanIsMeanOfLinearPower(tc)
            % A made-up table: half the azimuths at 10 dBi, half at 0 dBi,
            % so the mean power is (10 + 1) / 2 = 5.5, not 5 dBi.
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            path = fullfile(folder.Folder, 'table.csv');
            theta_deg = (-90:2:90).';
            values = repmat([10 * ones(1, 18), zeros(1, 18)], numel(theta_deg), 1);
            header = "theta_deg," + strjoin("phi_" + string(0:10:350), ",");
            writelines(header, path);
            writematrix([theta_deg, values], path, 'WriteMode', 'append');

            [pattern, raw] = gnssL1Support.patterns.readGps(path);
            tc.verifyEqual(pattern.off_boresight_deg, 0:2:90);
            tc.verifyEqual(pattern.gain_dbi, 10 * log10(5.5) * ones(1, 46), ...
                           'AbsTol', tc.mean_tolerance_db);
            tc.verifyEqual(raw.directivity_dbi, values(theta_deg >= 0, :));
            tc.verifyEqual(raw.phi_deg, 0:10:350);
        end

        function galileoWithoutFileErrors(tc)
            % An empty folder names the missing GRAP file.
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tc.verifyError(@() gnssL1Support.patterns.readGalileo(folder.Folder), ...
                           'gnssL1:patterns:readGalileo:NoFile');
        end

        function meanPowerAveragesLinearPower(tc)
            % Half the values 10 dB, half 0 dB, along either dimension: the
            % mean power is (10 + 1) / 2 = 5.5, not the 5 dB a mean of
            % decibels gives.
            values_db = [10 * ones(1, 4), zeros(1, 4)];
            expected_db = 10 * log10(5.5);
            along_rows_db = gnssL1Support.patterns.meanPowerDb(values_db, 2);
            tc.verifyEqual(along_rows_db, expected_db, ...
                           'AbsTol', tc.mean_tolerance_db);
            columns_db = [values_db; values_db].';
            along_columns_db = gnssL1Support.patterns.meanPowerDb(columns_db, 1);
            tc.verifyEqual(along_columns_db, [expected_db, expected_db], ...
                           'AbsTol', tc.mean_tolerance_db);
        end

        function galileoMeanLiesWithinItsCuts(tc)
            % 91 angles by 360 azimuths, averaged over the azimuths: the
            % mean at each angle lies between that angle's cuts.
            grap_folder = tc.grapFolderOrSkip();
            [pattern, raw] = gnssL1Support.patterns.readGalileo(grap_folder);
            tc.verifyEqual(pattern.off_boresight_deg, 0:90);
            tc.verifySize(raw.eirp_dbw, [360 91]);
            tc.verifyLessThanOrEqual(pattern.eirp_dbw, ...
                                     max(raw.eirp_dbw) + tc.mean_tolerance_db);
            tc.verifyGreaterThanOrEqual(pattern.eirp_dbw, ...
                                        min(raw.eirp_dbw) - tc.mean_tolerance_db);
        end

        function typesFollowGpsBlocks(tc)
            % The block from the name line for GPS, the file name otherwise.
            elements.name = ["GPS BIIR-2  (PRN 13)"; "GPS BIIRM-1 (PRN 31)"; ...
                             "GPS BIIF-1  (PRN 25)"; "GPS BIII-1  (PRN 04)"; ...
                             "COSMOS 2433 (720)"; "GSAT0101 (PRN E11)"; ...
                             "BEIDOU-3 M1 (C19)"];
            elements.constellation = ["gps"; "gps"; "gps"; "gps"; "glonass"; ...
                                      "galileo"; "beidou"];
            tc.verifyEqual(gnssL1Support.patterns.transmitterTypes(elements), ...
                           ["gps_iir"; "gps_iirm"; "gps_iif"; "gps_iii"; ...
                            "glonass"; "galileo"; "beidou"]);
        end

        function unknownGpsBlockErrors(tc)
            % A GPS name with no known block stops the run.
            elements.name = "GPS BIIA-10 (PRN 32)";
            elements.constellation = "gps";
            tc.verifyError(@() gnssL1Support.patterns.transmitterTypes(elements), ...
                           'gnssL1:patterns:transmitterTypes:UnknownBlock');
        end

        function patternsCarryEachTypesPower(tc)
            % Every GPS block is the GPS III EIRP; BeiDou is its shape
            % shifted by the power gap; Galileo is the GRAP mean less the
            % pilot share.
            grap_folder = tc.grapFolderOrSkip();
            patterns = gnssL1Support.patterns.forTypes(grap_folder, tc.gpsCsv());
            galileo = gnssL1Support.patterns.readGalileo(grap_folder);
            for block = ["gps_iir", "gps_iirm", "gps_iif"]
                tc.verifyEqual(patterns.(block).eirp_dbw, patterns.gps_iii.eirp_dbw, ...
                               block);
            end
            tc.verifyEqual(patterns.beidou.eirp_dbw - patterns.gps_iii.eirp_dbw, ...
                           tc.beidou_minus_iii_db * ones(1, 46), ...
                           'AbsTol', tc.power_tolerance_db);
            tc.verifyEqual(patterns.galileo.eirp_dbw, ...
                           galileo.eirp_dbw + tc.pilot_share_db, ...
                           'AbsTol', tc.power_tolerance_db);
            tc.verifyEqual(sort(string(fieldnames(patterns))), ...
                           sort(["gps_iir"; "gps_iirm"; "gps_iif"; "gps_iii"; ...
                                 "glonass"; "beidou"; "galileo"]));
        end

        function glonassPatternIsGpsWidened(tc)
            % Peters et al. 2026 eq. 4: GLONASS gain at theta is the GPS III
            % gain at theta - 2.5 deg. On the 2 deg grid, 10 deg reads
            % 7.5 deg, three quarters of the way from 6 to 8 deg, and 0 deg
            % reads 2.5 deg (mirrored), a quarter of the way from 2 to 4 deg.
            patterns = gnssL1Support.patterns.forTypes(tc.grapFolderOrSkip(), ...
                                                       tc.gpsCsv());
            gps = patterns.gps_iii;
            at = @(angle_deg) gps.eirp_dbw(gps.off_boresight_deg == angle_deg);
            expected_db = [0.75 * at(2) + 0.25 * at(4), ...
                           0.25 * at(6) + 0.75 * at(8)] + tc.glonass_minus_iii_db;
            glonass = patterns.glonass;
            tc.verifyEqual(glonass.off_boresight_deg, gps.off_boresight_deg);
            checked = ismember(glonass.off_boresight_deg, [0 10]);
            tc.verifyEqual(glonass.eirp_dbw(checked), expected_db, ...
                           'AbsTol', tc.power_tolerance_db);
        end

        function powerLabelsNameEachTypesPower(tc)
            % The legend labels state the powers that the EIRP carries.
            patterns = gnssL1Support.patterns.forTypes(tc.grapFolderOrSkip(), ...
                                                       tc.gpsCsv());
            tc.verifyEqual(patterns.gps_iir.power_text, "transmit power 11.9 dBW");
            tc.verifyEqual(patterns.beidou.power_text, "transmit power 7.4 dBW");
            tc.verifyEqual(patterns.glonass.power_text, ...
                           "transmit power 7.1 dBW, widened 2.5 deg");
            minus_sign = char(8722);
            tc.verifyEqual(patterns.galileo.power_text, ...
                           "GRAP EIRP " + minus_sign + "3 dB");
        end

    end

    methods

        function path = gpsCsv(~)
            % The GPS III table; this file is in
            % tests/unit/experiments/gnss_l1/patterns/, six folders below the
            % repository root.
            here = mfilename('fullpath');
            tests_folder = fileparts(fileparts(fileparts(fileparts(fileparts(here)))));
            root = fileparts(tests_folder);
            path = fullfile(root, 'data', 'gnss_l1', ...
                            'gps_iii_svn79_l1_directivity.csv');
        end

        function folder = grapFolderOrSkip(tc)
            % The GRAP folder from the local config; a machine without it skips.
            try
                settings = emframe.de440.readSettings(coa.sim.ephemerisConfigPath(), ...
                                                      "GNSS_PATTERNS_ROOT");
            catch failure
                no_settings = startsWith(failure.identifier, ...
                                         'emframe:de440:readSettings:');
                tc.assumeFalse(no_settings, ['GNSS_PATTERNS_ROOT is not set here: ' ...
                                             failure.message]);
                rethrow(failure);
            end
            folder = fullfile(settings.GNSS_PATTERNS_ROOT, 'galileo');
        end

    end
end
