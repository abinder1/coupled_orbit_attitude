% Copyright (c) 2026 Andrew Binder
function plan = buildfile
    % BUILDFILE Build and test coupled_orbit_attitude.
    %   buildtool          -> setup, check, test (default)
    %   buildtool test     -> same as above
    %   buildtool quick    -> setup, then the tests not tagged Slow (normal commits)
    %   buildtool compile  -> compile the integrations (needs MATLAB Coder; optional)
    %   buildtool clean    -> delete the XML test and coverage results in test_results/
    %   buildtool graph    -> rebuild the knowledge graph (mgraph update)
    % check runs the Code Analyzer on toolbox/; test runs every test under
    % tests/ with coverage of toolbox/.
    % Requires MATLAB R2024a or later.

    import matlab.buildtool.tasks.*
    import matlab.unittest.selectors.HasTag

    plan = buildplan(localfunctions);

    plan("clean") = CleanTask;
    plan("check") = CodeIssuesTask("toolbox");
    plan("test")  = TestTask("tests", ...
                             "SourceFiles", "toolbox", ...
                             "TestResults", "test_results/test-results.xml", ...
                             "CodeCoverageResults", "test_results/coverage.xml");
    plan("quick") = TestTask("tests", "Selector", ~HasTag("Slow"));

    plan("check").Dependencies = "setup";
    plan("test").Dependencies  = ["setup", "check"];
    plan("quick").Dependencies = "setup";
    plan("compile").Dependencies = "setup";
    plan.DefaultTasks = "test";
end

function setupTask(~)
    % Put the toolbox, the filter experiment and the ephem_integrator toolbox on
    % the path, and tests/support, whose TestPathFixture every test class
    % loads.
    root = fileparts(mfilename("fullpath")); % folder holding buildfile (project root)

    % A clone made without --recurse-submodules leaves the emframe submodule
    % empty, and the tests then fail far from the cause: name it here.
    emframe = fullfile(root, "external", "ephem_integrator", "toolbox");
    if ~isfolder(emframe)
        error("buildfile:missingSubmodule", ...
              "The emframe submodule is missing (no %s). Run: " + ...
              "git submodule update --init --recursive", emframe);
    end

    addpath(fullfile(root, "toolbox"), ...
            fullfile(root, "experiments", "tether_filter"), ...
            fullfile(root, "external", "ephem_integrator", "toolbox"), ...
            fullfile(root, "tests", "support"));
end

function compileTask(~)
    % Compile the integrations to MEX functions, which then replace their
    % MATLAB source until a toolbox file changes.
    coa.compiled.build();
end

function graphTask(~)
    % Rebuild the mgraph knowledge graph in graphify-out/ if it is out of date.
    root = fileparts(mfilename("fullpath"));
    status = system("mgraph update """ + root + """");
    if status ~= 0
        error("buildfile:graph", "mgraph update failed (exit code %d).", status);
    end
end
