% Copyright (c) 2026 Andrew Binder

classdef TetherQuasiHaloDemoTest < matlab.unittest.TestCase
    % Tests for the experiments/tether_quasi_halo demo's run-window check,
    % which runs before any DE440 data is loaded (no derivation equation).
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'), ...
                    fullfile(root, 'experiments', 'tether_quasi_halo'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function rejectsRunsOffTheQuasiHalo(tc)
            % A run that starts before the quasi-halo, or ends after it, stops
            % before the slow DE440 load.
            options = tetherQuasiHaloSupport.demoOptions();
            halo = load(options.halo_path, 'halo').halo;
            run = @(start_et) runFrom(options, start_et);
            id = 'tetherQuasiHaloSupport:runDemo:OutsideQuasiHalo';
            tc.verifyError(@() run(halo.segment_sample_et_tdb_s(1, 1) - 1), id);
            tc.verifyError(@() run(halo.segment_sample_et_tdb_s(end, end) - 86400), id);
        end

    end
end

function runFrom(options, start_et)
    % Run the demo from start_et with otherwise default options.
    options.start_et = start_et;
    tetherQuasiHaloSupport.runDemo(options);
end
