% Copyright (c) 2026 Andrew Binder

classdef TestPathFixture < matlab.unittest.fixtures.Fixture
    % TESTPATHFIXTURE Put every repository folder the tests use on the path.
    %   Test classes share it through the class attribute
    %   SharedTestFixtures = {TestPathFixture}, so the path is set once per
    %   test run and restored after the last class that uses it. Its own
    %   folder, tests/support, must already be on the path when a test class
    %   loads; buildtool's setup task puts it there. The tests may run without
    %   compiled code, so it allows that too.

    methods

        function setup(fixture)
            % Add the folders, and restore the previous path at teardown.
            root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            ephem_integrator = fullfile(root, 'external', 'ephem_integrator');
            import matlab.unittest.fixtures.EnvironmentVariableFixture
            import matlab.unittest.fixtures.SuppressedWarningsFixture
            allow = EnvironmentVariableFixture("COA_ALLOW_UNCOMPILED", "1");
            fixture.applyFixture(allow);
            quiet = SuppressedWarningsFixture('coa:compiled:isCurrent:NotCurrent');
            fixture.applyFixture(quiet);
            original_path = path;
            fixture.addTeardown(@path, original_path);
            addpath(fullfile(root, 'toolbox'), ...
                    fullfile(root, 'tests', 'support'), ...
                    fullfile(root, 'tests', 'reference'), ...
                    fullfile(ephem_integrator, 'toolbox'), ...
                    fullfile(ephem_integrator, 'tests', 'support'), ...
                    fullfile(root, 'experiments', 'tether_filter'), ...
                    fullfile(root, 'experiments', 'tether_dynamics'), ...
                    fullfile(root, 'experiments', 'tether_quasi_halo'), ...
                    fullfile(root, 'experiments', 'ephemeris_halo'), ...
                    fullfile(root, 'experiments', 'gnss_l1'));
        end

    end
end
