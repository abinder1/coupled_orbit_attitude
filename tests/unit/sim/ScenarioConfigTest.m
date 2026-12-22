% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        ScenarioConfigTest < matlab.unittest.TestCase
    % Tests for coa.sim.ScenarioConfig (eq:pf-calibrated-psd)

    methods (Test)

        function derivesDurationAndDefaultSchedule(tc)
            % duration is duration_s / time_scale; the default schedule spaces the
            % updates evenly so the last falls the margin before the end (hand-worked).
            config = coa.sim.ScenarioConfig('duration_s', 7200, 'time_scale', 3600, ...
                                            'measurement_count', 4, ...
                                            'final_measurement_margin_min', 20);
            tc.verifyEqual(config.duration, 2);
            % Last update 20 min before the 2 h end: every 25 min.
            tc.verifyEqual(config.measurement_times, (1:4) * 1500 / 3600, ...
                           'AbsTol', 1e-15);
        end

        function defaultSpringDamperIsCriticallyDampedAtSpinRate(tc)
            % 100 km on a 1000 km scale is 0.1 and a 0.01 rad/s spin on a 50 s scale
            % is 0.5, so critical damping gives k = 0.5^2 = 0.25 and c = 2 * 0.5 = 1.
            config = coa.sim.ScenarioConfig('tether_length_km', 100, ...
                                            'length_scale', 1000, ...
                                            'spin_rate', 0.01, 'time_scale', 50);
            spring = config.spring_damper;

            tc.verifyEqual(spring.initial_length, 0.1);
            tc.verifyEqual(spring.stiffness, 0.25, 'RelTol', 1e-15);
            tc.verifyEqual(spring.damping, 1, 'RelTol', 1e-15);
            tc.verifyEqual(config.measurement_sensors, coa.meas.sensorNames());
        end

        function derivedValuesFollowBaseValues(tc)
            % After time_scale changes, duration and process_noise must be recomputed
            % from the new value, not kept from construction.
            config = coa.sim.ScenarioConfig();
            config.time_scale = 2 * config.time_scale;

            tc.verifyEqual(config.duration, config.duration_s / config.time_scale);
            tc.verifyEqual(config.process_noise, ...
                           coa.sim.internal.estimate.calibratedProcessNoise(config));
        end

        function overridesPersistAfterBaseChanges(tc)
            % Explicit spring, schedule and noise values must survive changes to the
            % spin rate and update count they would otherwise be derived from.
            spring = struct('initial_length', 1, 'stiffness', 2, 'damping', 3);
            noise = struct('tension_psd', 1);
            config = coa.sim.ScenarioConfig('spring_damper', spring, ...
                                            'measurement_times', [0.01, 0.03], ...
                                            'process_noise', noise);
            config.spin_rate = 1;
            config.measurement_count = 5;

            tc.verifyEqual(config.spring_damper, spring);
            tc.verifyEqual(config.measurement_times, [0.01, 0.03]);
            tc.verifyEqual(config.process_noise, noise);
            config.spring_damper.damping = 7;

            tc.verifyEqual(config.spring_damper.damping, 7);
        end

        function reversedSpinKeepsPositiveDamping(tc)
            % A spin about -z has the same stiffness and damping as one about +z.
            forward = coa.sim.ScenarioConfig('spin_rate', 0.01);
            reversed = coa.sim.ScenarioConfig('spin_rate', -0.01);

            tc.verifyGreaterThan(forward.spring_damper.damping, 0);
            tc.verifyEqual(reversed.spring_damper, forward.spring_damper);
        end

        function rejectsNonUnitTetherDirection(tc)
            % [1; 1; 0] would start the tether sqrt(2) too long; a direction
            % normalized in double precision passes.
            id = 'coa:sim:ScenarioConfig:TetherDirection';
            for direction = {[1; 1; 0], [0; 0; 0], [1; NaN; 0], [1 + 1e-9; 0; 0]}
                tc.verifyError(@() coa.sim.ScenarioConfig('tether_direction', ...
                                                          direction{1}), id);
            end
            for phase = linspace(0, 2 * pi, 50)
                direction = [cos(phase); sin(phase); 0];
                config = coa.sim.ScenarioConfig('tether_direction', direction);
                tc.verifyEqual(config.tether_direction, direction);
            end
        end

        function rejectsMeasurementsOutsideTheScenario(tc)
            % Updates must lie in (0, duration]: a margin that uses up the whole
            % duration, a time of zero and a time past the end each say so.
            id = 'coa:sim:ScenarioConfig:MeasurementTimes';
            for duration_s = [1200, 1800]
                config = coa.sim.ScenarioConfig('duration_s', duration_s, ...
                                                'final_measurement_margin_min', 30);
                tc.verifyError(@() config.measurement_times, id);
            end
            % Without a margin the last default time is the end, not a rounding
            % error past it, for any count.
            for count = 1:200
                config = coa.sim.ScenarioConfig('measurement_count', count, ...
                                                'final_measurement_margin_min', 0);
                tc.verifyEqual(config.measurement_times(end), config.duration);
            end

            tc.verifyError(@() coa.sim.ScenarioConfig('measurement_times', [0, 1]), ...
                           'MATLAB:validators:mustBePositive');

            % The end itself is allowed, and is checked against the final
            % duration, whichever was set first.
            config = coa.sim.ScenarioConfig('measurement_times', [1, 2], ...
                                            'duration_s', 7200, 'time_scale', 3600);
            tc.verifyEqual(config.measurement_times, [1, 2]);
            config.duration_s = 7199;
            tc.verifyError(@() config.measurement_times, id);
        end

        function rejectsInvalidValues(tc)
            % Each invalid setting must raise its own id: coa's for missing struct
            % fields, unordered times and unknown sensors, MATLAB's for the rest.
            tc.verifyError(@() coa.sim.ScenarioConfig('spring_damper', struct()), ...
                           'coa:sim:ScenarioConfig:MissingField');
            sigma = struct('com_position', 1);

            tc.verifyError(@() coa.sim.ScenarioConfig('initial_sigma', sigma), ...
                           'coa:sim:ScenarioConfig:MissingField');
            tc.verifyError(@() coa.sim.ScenarioConfig('measurement_times', [2, 1]), ...
                           'coa:sim:ScenarioConfig:MeasurementTimes');
            tc.verifyError(@() coa.sim.ScenarioConfig('mass_2_fraction', 1), ...
                           'MATLAB:validators:mustBeInRange');
            tc.verifyError(@() coa.sim.ScenarioConfig('halo_state', zeros(5, 1)), ...
                           'MATLAB:validation:IncompatibleSize');
            tc.verifyError(@() coa.sim.ScenarioConfig('duration_s', 0), ...
                           'MATLAB:validators:mustBePositive');
            tc.verifyError(@() coa.sim.ScenarioConfig('measurement_sensors', ...
                                                      "laser"), ...
                           'coa:meas:groups:UnknownSensor');
            tc.verifyError(@() coa.sim.ScenarioConfig('measurement_sensors', ...
                                                      strings(1, 0)), ...
                           'MATLAB:validators:mustBeNonempty');
            tc.verifyError(@() coa.sim.ScenarioConfig('unknown_setting', 1), ...
                           'MATLAB:TooManyInputs');
        end

        function simFunctionsRequireScenarioConfig(tc)
            % A plain struct with the needed fields must still be refused, since the
            % arguments block requires a coa.sim.ScenarioConfig.
            config = struct('length_scale', 1, 'time_scale', 1);

            noise_fn = @() coa.sim.internal.estimate.calibratedProcessNoise(config);
            tc.verifyError(noise_fn, 'MATLAB:validation:UnableToConvert');
        end

    end
end
