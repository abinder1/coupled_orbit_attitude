% Copyright (c) 2026 Andrew Binder

classdef EphemerisSetupTest < matlab.unittest.TestCase
    % Tests for coa.sim.loadEphemeris and coa.sim.prepareEphemeris.
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            addpath(fullfile(root, 'tests', 'support'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
            addpath(fullfile(root, 'external', 'ephem_integrator', 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function preparesScaledDefaultForceFromDeConstants(tc)
            % Check that it prepares scaled default force from DE constants.
            import coa.sim.ScenarioConfig
            import coa.sim.prepareEphemeris

            fixture = refinementPointwiseInputs();
            data = addDeConstants(fixture);
            config = ScenarioConfig('ephemeris_start_et', 0, 'duration_s', 86400, ...
                                    'length_scale', 384400, ...
                                    'time_scale', 375190.258892627);
            parameters = prepareEphemeris(config, data);
            force = emframe.makeForceModel(fixture.constants);
            scales = struct('length', config.length_scale, 'time', config.time_scale);
            reference = emframe.prepareScaledDynamics(data, [0, 86400], force, scales);
            tau = 0.1;
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            actual = emframe.dynamics.embRotating(tau, state, parameters);
            expected = emframe.dynamics.embRotating(tau, state, reference);

            tc.verifyEqual(actual, expected, 'RelTol', 1e-12, 'AbsTol', 1e-12);
            tc.verifyError(@() parameters.ephemeris.moon(-0.01), ...
                           'emframe:de440:prepareScalar:PreparedOutOfCoverage');
            tc.verifyError(@() parameters.ephemeris.moon(86400 / config.time_scale + ...
                                                         1e-6), ...
                           'emframe:de440:prepareScalar:PreparedOutOfCoverage');

            data.constant_names = data.constant_names(2:end);
            data.constant_values = data.constant_values(2:end);

            tc.verifyError(@() prepareEphemeris(config, data), ...
                           'emframe:de440:constants:MissingDeConstant');
        end

        function preparedWindowCoversRoundedDuration(tc)
            % At this start, start + duration_s - start rounds below duration_s.
            import coa.sim.ScenarioConfig
            import coa.sim.prepareEphemeris

            data = addDeConstants(refinementPointwiseInputs());
            config = ScenarioConfig('ephemeris_start_et', 43200.1, ...
                                    'duration_s', 3600.1, ...
                                    'length_scale', 384400, ...
                                    'time_scale', 375190.258892627);
            start = config.ephemeris_start_et;

            tc.assertLessThan((start + config.duration_s) - start, config.duration_s);
            parameters = prepareEphemeris(config, data);
            final_time = config.duration_s / config.time_scale;

            tc.verifyWarningFree(@() parameters.ephemeris.moon(final_time));
        end

        function loadsConfiguredFilesAndPreparesTheScenario(tc)
            % A stub reader stands in for the DE440 files; the loader must
            % pass it the configured paths and prepare what it returns.
            import coa.sim.ScenarioConfig
            import coa.sim.loadEphemeris
            import coa.sim.prepareEphemeris

            clearDe440Environment(tc);
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            data = addDeConstants(refinementPointwiseInputs());
            header = fullfile(folder.Folder, 'header.440');
            ascii = fullfile(folder.Folder, 'records.440');
            save(fullfile(folder.Folder, 'de440.mat'), 'data', 'header', 'ascii');
            reader_folder = fullfile(folder.Folder, '+emframe', '+de440');
            mkdir(reader_folder);
            writelines(["function data = readAscii(header, ascii)", ...
                        "    here = mfilename('fullpath');", ...
                        "    root = fileparts(fileparts(fileparts(here)));", ...
                        "    stored = load(fullfile(root, 'de440.mat'));", ...
                        "    assert(strcmp(header, stored.header));", ...
                        "    assert(strcmp(ascii, stored.ascii));", ...
                        "    data = stored.data;", ...
                        "end"], fullfile(reader_folder, 'readAscii.m'));
            addpath(folder.Folder);
            config_path = fullfile(folder.Folder, 'config.json');
            writelines(jsonencode(struct('EMFRAME_DE440_HEADER', header, ...
                                         'EMFRAME_DE440_ASCII', ascii)), config_path);
            config = ScenarioConfig('ephemeris_start_et', 0, 'duration_s', 86400);

            parameters = loadEphemeris(config, config_path);
            reference = prepareEphemeris(config, data);
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];

            tc.verifyEqual(emframe.dynamics.embRotating(0.1, state, parameters), ...
                           emframe.dynamics.embRotating(0.1, state, reference));
        end

    end
end

function data = addDeConstants(fixture)
    % Add the DE header constants (GMs in AU^3/day^2, AU, EMRAT) that
    % emframe.de440.constants reads.
    data = fixture.ephemeris;
    gm = fixture.constants.gm;
    combined_gm = [gm(1:3), gm(4) + gm(5), gm(6:11)];
    au = 149597870.7;
    data.constant_names = {'GMS', 'GM1', 'GM2', 'GMB', 'GM4', 'GM5', ...
                           'GM6', 'GM7', 'GM8', 'GM9', 'AU', 'EMRAT'};
    data.constant_values = [combined_gm * 86400^2 / au^3, au, gm(4) / gm(5)];
end

function clearDe440Environment(tc)
    % Unset the DE440 path variables for one test and restore them afterward.
    for name = ["EMFRAME_DE440_HEADER", "EMFRAME_DE440_ASCII"]
        tc.addTeardown(@setenv, name, getenv(name));
        setenv(name, '');
    end
end
