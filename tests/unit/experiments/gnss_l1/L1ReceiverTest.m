% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        L1ReceiverTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.l1Receiver (experiments/gnss_l1), on the
    % unit-circle Earth-Moon fixture: the Moon at (cos t, sin t, 0) with unit
    % separation, so L1 and the rotating axes are known in closed form.

    properties (Constant)
        % Earth-Moon distance the fixture's unit length stands for [km].
        length_km = 384400
        % Products of unit vectors and a length near 4e5 km: rounding near
        % 1e-10 km, so 1e-8 km is rounding with margin; axes near 1e-15.
        position_tolerance_km = 1e-8
        axes_tolerance = 1e-14
    end

    methods (Test)

        function receiverSitsOnTheEarthMoonLine(tc)
            % L1 lies x_l1 + mu of the way from Earth to the Moon.
            [parameters, epochs] = tc.circularParameters();
            receiver = gnssL1Support.l1Receiver(epochs, parameters);
            moon_direction = [cos(epochs); sin(epochs); zeros(size(epochs))];
            expected_km = (receiver.x_l1 + receiver.mu) * tc.length_km * moon_direction;
            tc.verifyEqual(receiver.receiver_km, expected_km, ...
                           'AbsTol', tc.position_tolerance_km);
            tc.verifyEqual(receiver.x_l1, gnssL1Support.l1Position(receiver.mu));
        end

        function axesFollowTheMoon(tc)
            % x toward the Moon, y along its motion, z the orbit normal.
            [parameters, epochs] = tc.circularParameters();
            receiver = gnssL1Support.l1Receiver(epochs, parameters);
            for k = 1:numel(epochs)
                t = epochs(k);
                expected = [cos(t), -sin(t), 0; sin(t), cos(t), 0; 0, 0, 1];
                tc.verifyEqual(receiver.rotating_axes(:, :, k), expected, ...
                               'AbsTol', tc.axes_tolerance);
            end
        end

    end

    methods

        function [parameters, epochs] = circularParameters(tc)
            % The unit-circle fixture, with scales whose time unit is one
            % second and origin zero, so epochs are solver times.
            parameters = testInputs.circularEphemerisInputs();
            parameters.ephemeris.scales = struct('origin_et', 0, 'time', 1, ...
                                                 'length', tc.length_km);
            epochs = [0, 0.7, 2.1];
        end

    end
end
