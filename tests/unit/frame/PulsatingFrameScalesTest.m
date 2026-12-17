% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PulsatingFrameScalesTest < matlab.unittest.TestCase
    % Tests for coa.frame.pulsatingFrameScales (eq:pf-kepler-rate)
    methods (Test)

        function derivativesMatchVaryingSeparation(tc)
            % Central differences of the separation along a quadratic Earth-Moon path
            % must match the analytic separation rate and acceleration and the
            % Kepler-rate derivative; the rate itself must be sqrt(GM / l^3).
            total_gm = 3.2;
            step = 1e-3;
            scales = @coa.frame.pulsatingFrameScales;

            for time = [-0.4, 0, 0.7]
                [separation, separation_rate, separation_accel, rate, rate_dot] = ...
                    scales(relativeState(time), total_gm);
                separation_plus = norm(relativeStatePosition(time + step));
                separation_minus = norm(relativeStatePosition(time - step));
                rate_plus = sqrt(total_gm / separation_plus^3);
                rate_minus = sqrt(total_gm / separation_minus^3);

                tc.verifyEqual(separation_rate, ...
                               (separation_plus - separation_minus) / (2 * step), ...
                               'AbsTol', 1e-8);
                tc.verifyEqual(separation_accel, ...
                               (separation_plus - 2 * separation + ...
                                separation_minus) / step^2, ...
                               'AbsTol', 1e-8);
                tc.verifyEqual(rate, sqrt(total_gm / separation^3), 'AbsTol', 1e-15);
                tc.verifyEqual(rate_dot, (rate_plus - rate_minus) / (2 * step), ...
                               'AbsTol', 1e-8);
            end
        end

        function fixedAndPhysicalScalesAgree(tc)
            % Inputs in km and s, with GM scaled to match, must give the nondimensional
            % outputs times the matching powers of the length and time scales (the
            % default ScenarioConfig Earth-Moon units).
            relative = relativeState(0.7);
            total_gm = 3.2;
            config = coa.sim.ScenarioConfig();
            length_scale = config.length_scale;
            time_scale = config.time_scale;
            physical_relative = relative .* ...
                [length_scale, length_scale / time_scale, ...
                 length_scale / time_scale^2];
            physical_gm = total_gm * length_scale^3 / time_scale^2;
            [separation, separation_rate, separation_accel, rate, rate_dot] = ...
                coa.frame.pulsatingFrameScales(relative, total_gm);
            [physical_length, physical_length_rate, physical_length_accel, ...
             physical_rate, physical_rate_dot] = ...
                coa.frame.pulsatingFrameScales(physical_relative, physical_gm);

            tc.verifyEqual(physical_length, length_scale * separation, 'RelTol', 1e-14);
            tc.verifyEqual(physical_length_rate, length_scale / time_scale * ...
                           separation_rate, 'RelTol', 1e-14);
            tc.verifyEqual(physical_length_accel, length_scale / time_scale^2 * ...
                           separation_accel, 'RelTol', 1e-14);
            tc.verifyEqual(physical_rate, rate / time_scale, 'RelTol', 1e-14);
            tc.verifyEqual(physical_rate_dot, rate_dot / time_scale^2, ...
                           'RelTol', 1e-14);
        end

        function rejectsCoincidentPrimaries(tc)
            % A zero Earth-Moon position must raise emframe's ZeroSeparation error.
            relative = relativeState(0);
            relative(:, 1) = 0;
            scales = @coa.frame.pulsatingFrameScales;
            identifier = 'emframe:orbit:earthMoonSeparation:ZeroSeparation';

            tc.verifyError(@() scales(relative, 3.2), identifier);
        end

        function rejectsNonpositiveGravity(tc)
            % A zero total GM must fail the mustBePositive validator.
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
