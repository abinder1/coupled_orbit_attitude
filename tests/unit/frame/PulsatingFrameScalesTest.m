% Copyright (c) 2026 Andrew Binder

classdef PulsatingFrameScalesTest < matlab.unittest.TestCase
    % Tests for coa.frame.pulsatingFrameScales (eq:pf-kepler-rate)
    methods (TestMethodSetup)

        function addToolboxPath(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function derivativesMatchVaryingSeparation(tc)
            % Check that the derivatives match a varying separation.
            total_gm = 3.2;
            step = 1e-3;
            scales = @coa.frame.pulsatingFrameScales;

            for time = [-0.4, 0, 0.7]
                [length, length_rate, length_accel, rate, rate_dot] = ...
                    scales(relativeState(time), total_gm);
                length_plus = norm(relativeStatePosition(time + step));
                length_minus = norm(relativeStatePosition(time - step));
                rate_plus = sqrt(total_gm / length_plus^3);
                rate_minus = sqrt(total_gm / length_minus^3);

                tc.verifyEqual(length_rate, ...
                               (length_plus - length_minus) / (2 * step), ...
                               'AbsTol', 1e-8);
                tc.verifyEqual(length_accel, ...
                               (length_plus - 2 * length + length_minus) / step^2, ...
                               'AbsTol', 1e-8);
                tc.verifyEqual(rate, sqrt(total_gm / length^3), 'AbsTol', 1e-15);
                tc.verifyEqual(rate_dot, (rate_plus - rate_minus) / (2 * step), ...
                               'AbsTol', 1e-8);
            end
        end

        function fixedAndPhysicalScalesAgree(tc)
            % Check that fixed and physical scales agree.
            relative = relativeState(0.7);
            total_gm = 3.2;
            length_scale = 384400;
            time_scale = 375190;
            physical_relative = relative .* ...
                [length_scale, length_scale / time_scale, ...
                 length_scale / time_scale^2];
            physical_gm = total_gm * length_scale^3 / time_scale^2;
            [length, length_rate, length_accel, rate, rate_dot] = ...
                coa.frame.pulsatingFrameScales(relative, total_gm);
            [physical_length, physical_length_rate, physical_length_accel, ...
             physical_rate, physical_rate_dot] = ...
                coa.frame.pulsatingFrameScales(physical_relative, physical_gm);

            tc.verifyEqual(physical_length, length_scale * length, 'RelTol', 1e-14);
            tc.verifyEqual(physical_length_rate, length_scale / time_scale * ...
                           length_rate, 'RelTol', 1e-14);
            tc.verifyEqual(physical_length_accel, length_scale / time_scale^2 * ...
                           length_accel, 'RelTol', 1e-14);
            tc.verifyEqual(physical_rate, rate / time_scale, 'RelTol', 1e-14);
            tc.verifyEqual(physical_rate_dot, rate_dot / time_scale^2, ...
                           'RelTol', 1e-14);
        end

        function rejectsCoincidentPrimaries(tc)
            % Check that it rejects coincident primaries.
            relative = relativeState(0);
            relative(:, 1) = 0;
            scales = @coa.frame.pulsatingFrameScales;
            identifier = 'emframe:orbit:earthMoonSeparation:ZeroSeparation';

            tc.verifyError(@() scales(relative, 3.2), identifier);
        end

        function rejectsNonpositiveGravity(tc)
            % Check that it rejects nonpositive gravity.
            scales = @coa.frame.pulsatingFrameScales;

            tc.verifyError(@() scales(relativeState(0), 0), ...
                           'MATLAB:validators:mustBePositive');
        end

    end
end

function relative = relativeState(time)
    % Earth-Moon [position, velocity, acceleration] on a constant-acceleration path.
    position = relativeStatePosition(time);
    velocity = [0.2; -0.15; 0.1] + time * [-0.04; 0.03; 0.02];
    acceleration = [-0.04; 0.03; 0.02];
    relative = [position, velocity, acceleration];
end

function position = relativeStatePosition(time)
    % Position of relativeState at time, for finite differences.
    position = [2.5; -1.2; 0.8] + time * [0.2; -0.15; 0.1] + ...
               0.5 * time^2 * [-0.04; 0.03; 0.02];
end
