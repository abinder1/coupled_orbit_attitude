% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        TetherAccelerationComparisonTest < matlab.unittest.TestCase
    % Smoke test of the script experiments/tether_filter/tetherAccelerationComparison
    % (no derivation equation).
    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function runsToTheEndWithoutDe440(tc)
            % The script reports and plots on a synthetic ephemeris. Its local
            % functions do not see its imports, so only running it shows that
            % every name they call resolves.
            script = copyScriptBesideStubLoader(tc);
            existing = watchFigures(tc);

            printed = evalc('runScript(script)');

            tc.verifySubstring(printed, 'ephemeris - filter model');
            tc.verifySubstring(printed, 'Body 2 minus body 1');
            fig = newFigures(existing);
            tc.assertNumElements(fig, 1);

            % A signed and a magnitude panel for each of the five groups.
            tc.verifyNumElements(findall(fig, 'Type', 'axes'), 10);
        end

    end
end

function script = copyScriptBesideStubLoader(tc)
    % Copy the script into a temporary repository layout whose toolbox/ holds
    % only a coa.sim.loadEphemeris that returns the synthetic ephemeris. The
    % script puts the toolbox/ two levels above itself first on the path, so
    % the copy finds the stub before the real loader.
    folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
    script_folder = fullfile(folder, 'experiments', 'tether_filter');
    stub_folder = fullfile(folder, 'toolbox', '+coa', '+sim');
    mkdir(script_folder);
    mkdir(stub_folder);
    mkdir(fullfile(folder, 'external', 'ephem_integrator', 'toolbox'));
    copyfile(which('tetherAccelerationComparison'), script_folder);
    writelines(["function parameters = loadEphemeris(~, ~)", ...
                "    parameters = testInputs.syntheticEphemerisInputs();", ...
                "end"], fullfile(stub_folder, 'loadEphemeris.m'));
    script = fullfile(script_folder, 'tetherAccelerationComparison.m');

    % Undo the script's addpath calls before the folder is deleted.
    tc.addTeardown(@path, path);
end

function runScript(script)
    % Run the script in this workspace, which its clear command empties.
    run(script);
end
