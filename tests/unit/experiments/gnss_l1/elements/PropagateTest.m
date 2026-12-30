% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PropagateTest < matlab.unittest.TestCase
    % Tests for the GNSS element reader and SGP4 propagator of gnssL1Support
    % (experiments/gnss_l1). They need Mice and a leapseconds kernel named in
    % the local configuration (data/gnss_l1/README.md); without them the
    % tests are marked Incomplete, not failed.

    properties (Constant)
        % Vallado et al. 2006, "Revisiting Spacetrack Report #3", Appendix C:
        % satellite 00005 three days after its element epoch.
        vallado_lines = ["VALLADO APPENDIX C"; ...
                         "1 00005U 58002B   00179.78495062  .00000023  " + ...
                         "00000-0  28098-4 0  4753"; ...
                         "2 00005  34.2682 348.7242 1859667 331.7664  " + ...
                         "19.3264 10.82419157413667"]
        vallado_days_after_epoch = 3
        seconds_per_day = 86400
        vallado_j2000_km = [-9059.9413786; 4659.6972000; 813.9588875]

        % Vallado truncates the IAU 1980 nutation to 4 terms; SPICE uses all
        % 106. The dropped terms, about 0.02 arcsec at this 10,000 km radius,
        % move the J2000 position by about 1 m; his TEME position matches
        % Mice's SGP4 to 3 mm. A missing, reversed or true-of-date rotation
        % is off by 0.1 to 1 km.
        vallado_tolerance_km = 2e-3

        % GPS semi-major axis, and how far one satellite's mean radius over
        % a day (about two orbits) may sit from it. Eccentricity up to 0.022
        % adds a*e^2/2 = 6.4 km; SGP4's resonance terms for 12-hour orbits
        % and the window not being whole orbits add the rest: the snapshot's
        % largest offset is 17 km. 25 km still catches a unit error or the
        % wrong constellation's file. Radii cannot show frame errors; the
        % Vallado test covers those.
        gps_semi_major_axis_km = 26560
        gps_radius_tolerance_km = 25
        radius_sample_s = 1800
        snapshot = "celestrak_20261229"
    end

    properties
        kernels  % onCleanup that unloads the SPICE kernels
    end

    methods (TestClassSetup)

        function loadSpiceOrSkip(tc)
            % Load Mice and the kernels; a machine without them skips.
            try
                config_path = coa.sim.ephemerisConfigPath();
                tc.kernels = gnssL1Support.elements.loadSpice(config_path);
            catch failure
                no_settings = startsWith(failure.identifier, ...
                                         'emframe:de440:readSettings:');
                tc.assumeFalse(no_settings, ['Mice is not configured here: ' ...
                                             failure.message]);
                rethrow(failure);
            end
        end

    end

    methods (Test)

        function matchesValladoJ2000Example(tc)
            % SGP4 plus the TEME-to-J2000 rotation reproduce the published case.
            import matlab.unittest.fixtures.TemporaryFolderFixture
            folder = tc.applyFixture(TemporaryFolderFixture).Folder;
            writelines(tc.vallado_lines, fullfile(folder, 'vallado.tle'));
            elements = gnssL1Support.elements.read(folder);

            days = tc.vallado_days_after_epoch;
            et = elements.epoch_et + days * tc.seconds_per_day;
            position = gnssL1Support.elements.propagate(elements, et);

            tc.verifyEqual(position, tc.vallado_j2000_km, ...
                           'AbsTol', tc.vallado_tolerance_km);
        end

        function gpsRadiiMatchTheConstellation(tc)
            % Every saved GPS satellite circles at the GPS semi-major axis.
            % This file is in tests/unit/experiments/gnss_l1/elements/: six
            % folders up is the repository root.
            here = mfilename('fullpath');
            tests_folder = fileparts(fileparts(fileparts(fileparts(fileparts(here)))));
            root = fileparts(tests_folder);
            snapshot = fullfile(root, 'data', 'gnss_l1', tc.snapshot);
            elements = gnssL1Support.elements.read(snapshot);
            is_gps = elements.constellation == "gps";
            tc.assertGreaterThan(nnz(is_gps), 0);

            % One day after the newest element epoch, every 30 minutes.
            start = max(elements.epoch_et);
            epochs = start + (0:tc.radius_sample_s:tc.seconds_per_day);
            positions = gnssL1Support.elements.propagate(elements, epochs);
            radii = squeeze(vecnorm(positions(:, :, is_gps), 2, 1));
            mean_radius = mean(radii, 1);

            tc.verifyEqual(mean_radius, ...
                           repmat(tc.gps_semi_major_axis_km, size(mean_radius)), ...
                           'AbsTol', tc.gps_radius_tolerance_km);
        end

        function serviceMessageIsNotElements(tc)
            % A CelesTrak reply that is a message, not elements, errors.
            reply = "No GP data found";
            tc.verifyError(@() gnssL1Support.elements.splitLines(reply, "test"), ...
                           'gnssL1:elements:splitLines:NotElements');
        end

        function splitterReturnsOneRowPerSatellite(tc)
            % Name, line 1 and line 2 of each satellite, trailing spaces gone.
            text = join(tc.vallado_lines + "  ", newline) + newline;
            satellites = gnssL1Support.elements.splitLines(text, "test");
            tc.verifyEqual(satellites, tc.vallado_lines');
        end

        function readerRejectsEmptyAndBrokenFolders(tc)
            % No .tle file, or a file not three lines per satellite, errors.
            import matlab.unittest.fixtures.TemporaryFolderFixture
            folder = tc.applyFixture(TemporaryFolderFixture).Folder;
            tc.verifyError(@() gnssL1Support.elements.read(folder), ...
                           'gnssL1:elements:read:NoFiles');

            writelines(tc.vallado_lines(1:2), fullfile(folder, 'broken.tle'));
            tc.verifyError(@() gnssL1Support.elements.read(folder), ...
                           'gnssL1:elements:splitLines:NotElements');
        end

    end
end
