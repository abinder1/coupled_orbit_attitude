% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        EphemerisSetupTest < matlab.unittest.TestCase
    % Tests for coa.sim.loadEphemeris, coa.sim.prepareEphemeris and
    % coa.sim.ephemerisConfigPath.
    methods (Test)

        function configPathSitsBesideItsTrackedExample(tc)
            % The local DE440 config is config/ephemeris-truth-config.json,
            % in the folder of the tracked example it is copied from.
            config_path = coa.sim.ephemerisConfigPath();
            [folder, name, extension] = fileparts(config_path);

            tc.verifyEqual(name + extension, "ephemeris-truth-config.json");
            tc.verifyTrue(isfile(fullfile(folder, ...
                                          "ephemeris-truth-config.example.json")));
        end

        function preparesScaledDefaultForceFromDeConstants(tc)
            % prepareEphemeris must match emframe.prepareScaledDynamics with the
            % fixture's force model, cover only [0, duration], and raise
            % MissingDeConstant when a DE constant is dropped.
            import coa.sim.ScenarioConfig
            import coa.sim.prepareEphemeris

            fixture = peerFixtureInputs();
            data = addDeConstants(fixture);
            config = ScenarioConfig('ephemeris_start_et', 0, ...
                                    'duration_s', coa.util.secondsPerDay());
            parameters = prepareEphemeris(config, data);
            force = emframe.makeForceModel(fixture.constants);
            scales = struct('length', config.length_scale, 'time', config.time_scale);
            reference = emframe.prepareScaledDynamics(data, [0, config.duration_s], ...
                                                      force, scales);
            tau = 0.1;
            state = testInputs.cislunarState();
            actual = emframe.dynamics.embRotating(tau, state, parameters);
            expected = emframe.dynamics.embRotating(tau, state, reference);

            tc.verifyEqual(actual, expected, 'RelTol', 1e-12);
            tc.verifyError(@() parameters.ephemeris.moon(-0.01), ...
                           'emframe:de440:prepareScalar:PreparedOutOfCoverage');
            end_tau = config.duration_s / config.time_scale;
            tc.verifyError(@() parameters.ephemeris.moon(end_tau + 1e-6), ...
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

            data = addDeConstants(peerFixtureInputs());
            config = ScenarioConfig('ephemeris_start_et', 43200.1, ...
                                    'duration_s', 3600.1);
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
            data = addDeConstants(peerFixtureInputs());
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
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
            config_path = fullfile(folder.Folder, 'config.json');
            writelines(jsonencode(struct('EMFRAME_DE440_HEADER', header, ...
                                         'EMFRAME_DE440_ASCII', ascii)), config_path);
            config = ScenarioConfig('ephemeris_start_et', 0, ...
                                    'duration_s', coa.util.secondsPerDay());

            parameters = loadEphemeris(config, config_path);
            reference = prepareEphemeris(config, data);
            state = testInputs.cislunarState();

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
    day = coa.util.secondsPerDay();
    data.constant_values = [combined_gm * day^2 / au^3, au, gm(4) / gm(5)];
end

function clearDe440Environment(tc)
    % Unset the DE440 path variables for one test and restore them afterward.
    for name = ["EMFRAME_DE440_HEADER", "EMFRAME_DE440_ASCII"]
        tc.addTeardown(@setenv, name, getenv(name));
        setenv(name, '');
    end
end
