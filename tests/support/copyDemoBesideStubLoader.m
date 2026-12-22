% Copyright (c) 2026 Andrew Binder

function demo = copyDemoBesideStubLoader(tc, name, inputs)
    % COPYDEMOBESIDESTUBLOADER Copy a demo next to a loader of synthetic ephemerides.
    %   demo = copyDemoBesideStubLoader(tc, name, inputs) copies the experiment
    %   file name.m into a temporary repository layout whose toolbox/ holds only
    %   a coa.sim.loadEphemeris that returns testInputs.<inputs>(). The demo
    %   puts the toolbox/ two levels above itself first on the path, so the copy
    %   finds the stub before the real loader and runs without DE440. demo is
    %   the copy's path; the test case tc removes it and restores the path.
    arguments
        tc (1, 1) matlab.unittest.TestCase
        name (1, 1) string
        inputs (1, 1) string
    end
    folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
    demo_folder = fullfile(folder, 'experiments', 'demo');
    stub_folder = fullfile(folder, 'toolbox', '+coa', '+sim');
    mkdir(demo_folder);
    mkdir(stub_folder);
    mkdir(fullfile(folder, 'external', 'ephem_integrator', 'toolbox'));
    copyfile(which(name), demo_folder);
    writelines(["function parameters = loadEphemeris(~, ~)", ...
                "    parameters = testInputs." + inputs + "();", ...
                "end"], fullfile(stub_folder, 'loadEphemeris.m'));
    demo = fullfile(demo_folder, name + ".m");

    % Undo the demo's addpath calls before the folder is deleted.
    tc.addTeardown(@path, path);
end
