% Copyright (c) 2026 Andrew Binder

classdef QuasiHaloReferenceTest < matlab.unittest.TestCase
    % Tests for coa.sim.quasiHaloReference on a two-segment quasi-halo built
    % from the circular fixture (numerical; no derivation equation).
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'), fullfile(root, 'tests', 'support'), ...
                    fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function referenceFollowsTheSegmentContainingEachTime(tc)
            % Interior times match their own segment, and a patch time takes the
            % later segment, so the patch defect shows as a jump.
            [halo, config, parameters, segment_1, segment_2] = twoSegmentHalo();
            times = [0.05, 0.12, 0.2, 0.27, 0.3];
            actual = coa.sim.quasiHaloReference(halo, times, config, parameters);
            expected = [deval(segment_1, times(1:2)), deval(segment_2, times(3:5))];
            tc.verifyEqual(actual, expected, 'AbsTol', 1e-10);
            tc.verifyGreaterThan(norm(actual(:, 3) - segment_1.y(:, end)), 1e-7);
        end

        function rejectsTimesOffTheQuasiHalo(tc)
            % Times before the first or after the last segment raise an error,
            % as do a halo saved with other length and time scales and a halo
            % missing a field.
            [halo, config, parameters] = twoSegmentHalo();
            reference = @coa.sim.quasiHaloReference;
            prefix = 'coa:sim:quasiHaloReference:';
            tc.verifyError(@() reference(halo, -0.01, config, parameters), ...
                           [prefix, 'OutsideQuasiHalo']);
            tc.verifyError(@() reference(halo, 0.31, config, parameters), ...
                           [prefix, 'OutsideQuasiHalo']);
            config.length_scale = 1000;
            tc.verifyError(@() reference(halo, 0.1, config, parameters), ...
                           [prefix, 'ScaleMismatch']);
            halo = rmfield(halo, 'segment_sample_pulsating');
            tc.verifyError(@() reference(halo, 0.1, config, parameters), ...
                           [prefix, 'MissingField']);
        end

    end
end

function [halo, config, parameters, segment_1, segment_2] = twoSegmentHalo()
    % Two circular-fixture segments on [0, 0.2] and [0.2, 0.3] with a 1e-6
    % patch defect, saved in the data/ephemeris_halo field layout. Scenario
    % time and fixture time coincide (start ET 0, unit time scale).

    % Two segments of one propagation, with the second start nudged by the
    % defect so the patch shows as a jump.
    [parameters, ~] = circularEphemerisInputs();
    rhs = @(time, state) emframe.dynamics.pulsatingRotating(time, state, parameters);
    ode_options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
    segment_1 = ode113(rhs, [0, 0.2], [0.83; 0; 0.12; 0; 0.24; 0], ode_options);
    patch_2 = segment_1.y(:, end) + [1e-6; 0; 0; 0; 0; 0];
    segment_2 = ode113(rhs, [0.2, 0.3], patch_2, ode_options);

    % Five saved samples per segment, as the halo struct stores them.
    sample_time = [linspace(0, 0.2, 5).', linspace(0.2, 0.3, 5).'];
    samples = cat(3, deval(segment_1, sample_time(:, 1)), ...
                  deval(segment_2, sample_time(:, 2)));
    halo = struct('length_scale_km', 1, 'time_scale_s', 1, ...
                  'segment_sample_et_tdb_s', sample_time, ...
                  'segment_sample_pulsating', samples);

    % Unit scales, so scenario time equals fixture time.
    config = coa.sim.ScenarioConfig('ephemeris_start_et', 0, 'length_scale', 1, ...
                                    'time_scale', 1, 'duration_s', 0.3);
end
