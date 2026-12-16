% Copyright (c) 2026 Andrew Binder

classdef LunarApsidesTest < matlab.unittest.TestCase
    % Tests lunar apsis classification and refinement (eq:hh-apsides).
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function eccentricKeplerApsidesInScaledAndPhysicalTime(tc)
            % Kepler-orbit apsides match the analytic epochs, in day-scaled and in ET-
            % second time.
            period_days = 10.3;
            epoch_days = 0.73;
            eccentricity = 0.2;
            day = 86400;
            parameters.ephemeris.moon = @(t) keplerMoon(t, period_days, ...
                                                        epoch_days, eccentricity);
            parameters.ephemeris.scales = struct('time', day);
            [perigee, apogee] = coa.frame.lunarApsides(parameters, [0, 23]);
            tc.verifyEqual(perigee, epoch_days + (0:2) * period_days, ...
                           'AbsTol', 1e-8);
            tc.verifyEqual(apogee, epoch_days + (0.5:1:1.5) * period_days, ...
                           'AbsTol', 1e-8);

            parameters.ephemeris = rmfield(parameters.ephemeris, 'scales');
            parameters.ephemeris.moon = @(seconds) ...
                physicalMoon(seconds, period_days, epoch_days, eccentricity);
            [physical_perigee, physical_apogee] = ...
                coa.frame.lunarApsides(parameters, day * [0, 23]);
            tc.verifyEqual(physical_perigee / day, perigee, 'AbsTol', 1e-8);
            tc.verifyEqual(physical_apogee / day, apogee, 'AbsTol', 1e-8);
        end

        function exactGridAndWindowRootsAreNotDuplicated(tc)
            % A root on a grid point or a window endpoint is reported once, with the
            % right type.
            parameters.ephemeris = struct('moon', @quadraticMoon, ...
                                          'scales', struct('time', 43200));
            [perigee, apogee] = coa.frame.lunarApsides(parameters, [0, 2]);
            tc.verifyEqual(perigee, 1);
            tc.verifyEmpty(apogee);
            [perigee, apogee] = coa.frame.lunarApsides(parameters, [1, 2]);
            tc.verifyEqual(perigee, 1);
            tc.verifyEmpty(apogee);
            [perigee, apogee] = coa.frame.lunarApsides(parameters, [0, 1]);
            tc.verifyEqual(perigee, 1);
            tc.verifyEmpty(apogee);
            parameters.ephemeris.moon = @quadraticApogeeMoon;
            [perigee, apogee] = coa.frame.lunarApsides(parameters, [0, 2]);
            tc.verifyEmpty(perigee);
            tc.verifyEqual(apogee, 1);
            [perigee, apogee] = coa.frame.lunarApsides(parameters, [1, 2]);
            tc.verifyEmpty(perigee);
            tc.verifyEqual(apogee, 1);
        end

        function ignoresStationaryNonCrossingAndEmptyWindow(tc)
            % A radial rate that touches zero without changing sign, or stays zero,
            % gives no apsis.
            parameters.ephemeris = struct('moon', @cubicMoon, ...
                                          'scales', struct('time', 43200));
            [perigee, apogee] = coa.frame.lunarApsides(parameters, [0, 2]);
            tc.verifyEmpty(perigee);
            tc.verifyEmpty(apogee);
            [perigee, apogee] = coa.frame.lunarApsides(parameters, [1, 2]);
            tc.verifyEmpty(perigee);
            tc.verifyEmpty(apogee);
            parameters.ephemeris.moon = @(~) [1, 0, -1; 0, 1, 0; 0, 0, 0];
            [perigee, apogee] = coa.frame.lunarApsides(parameters, [0, 2]);
            tc.verifyEmpty(perigee);
            tc.verifyEmpty(apogee);
        end

        function rejectsInvalidInputs(tc)
            % A reversed window and a nonfinite ephemeris raise errors.
            parameters.ephemeris = struct('moon', @quadraticMoon, ...
                                          'scales', struct('time', 43200));
            tc.verifyError(@() coa.frame.lunarApsides(parameters, [2, 1]), ...
                           'coa:frame:lunarApsides:InvalidWindow');
            parameters.ephemeris.moon = @(~) nan(3, 3);
            tc.verifyError(@() coa.frame.lunarApsides(parameters, [0, 2]), ...
                           'MATLAB:lunarApsides:expectedFinite');
        end

        function rejectsInvalidEphemeris(tc)
            % A missing, non-handle or column-short Moon ephemeris raises an error.
            window = [0, 2];
            no_ephemeris = struct();
            tc.verifyError(@() coa.frame.lunarApsides(no_ephemeris, window), ...
                           'coa:frame:lunarApsides:InvalidEphemeris');

            not_handle.ephemeris = struct('moon', 1);
            tc.verifyError(@() coa.frame.lunarApsides(not_handle, window), ...
                           'coa:frame:lunarApsides:InvalidEphemeris');

            two_columns.ephemeris = struct('moon', @(~) ones(3, 2));
            tc.verifyError(@() coa.frame.lunarApsides(two_columns, window), ...
                           'coa:frame:lunarApsides:InvalidEphemeris');
        end

        function rejectsInvalidScales(tc)
            % Scales without a positive time field raise errors.
            window = [0, 2];
            parameters.ephemeris = struct('moon', @quadraticMoon, 'scales', 1);
            tc.verifyError(@() coa.frame.lunarApsides(parameters, window), ...
                           'coa:frame:lunarApsides:InvalidScales');

            parameters.ephemeris.scales = struct('length', 1);
            tc.verifyError(@() coa.frame.lunarApsides(parameters, window), ...
                           'coa:frame:lunarApsides:InvalidScales');

            parameters.ephemeris.scales = struct('time', -1);
            tc.verifyError(@() coa.frame.lunarApsides(parameters, window), ...
                           'MATLAB:lunarApsides:expectedPositive');
        end

        function rejectsUnrepresentableGrid(tc)
            % A half-day step below the window's float spacing raises an error.
            huge_time_scale = 1e300;
            parameters.ephemeris = struct('moon', @quadraticMoon, ...
                                          'scales', struct('time', huge_time_scale));
            % The window starts away from 0 so that start + step rounds to start.
            tc.verifyError(@() coa.frame.lunarApsides(parameters, [1, 3]), ...
                           'coa:frame:lunarApsides:UnrepresentableGrid');
        end

    end
end

function relative = keplerMoon(time, period, epoch, eccentricity)
    % Earth-relative Moon [r, v, a] on a unit Kepler ellipse, perigee at epoch, time in
    % days.
    mean_motion = 2 * pi / period;
    mean_anomaly = mean_motion * (time - epoch);
    anomaly = mean_anomaly;
    for k = 1:10
        anomaly = anomaly - ...
                  (anomaly - eccentricity * sin(anomaly) - mean_anomaly) / ...
                  (1 - eccentricity * cos(anomaly));
    end
    position = [cos(anomaly) - eccentricity; ...
                sqrt(1 - eccentricity^2) * sin(anomaly); 0];
    velocity = mean_motion / (1 - eccentricity * cos(anomaly)) * ...
               [-sin(anomaly); sqrt(1 - eccentricity^2) * cos(anomaly); 0];
    acceleration = -mean_motion^2 * position / norm(position)^3;
    relative = [position, velocity, acceleration];
end

function relative = physicalMoon(seconds, period, epoch, eccentricity)
    % keplerMoon with time in seconds and rates scaled to match.
    day = 86400;
    relative = keplerMoon(seconds / day, period, epoch, eccentricity);
    relative = relative .* [1, 1 / day, 1 / day^2];
end

function relative = quadraticMoon(time)
    % Radial rate 2(t - 1): one perigee at t = 1.
    x = time - 1;
    relative = [2 + x^2, 2 * x, 2; 0, 0, 0; 0, 0, 0];
end

function relative = cubicMoon(time)
    % Radial rate 3(t - 1)^2: touches zero at t = 1 without crossing.
    x = time - 1;
    relative = [2 + x^3, 3 * x^2, 6 * x; 0, 0, 0; 0, 0, 0];
end

function relative = quadraticApogeeMoon(time)
    % Radial rate -2(t - 1): one apogee at t = 1.
    x = time - 1;
    relative = [4 - x^2, -2 * x, -2; 0, 0, 0; 0, 0, 0];
end
