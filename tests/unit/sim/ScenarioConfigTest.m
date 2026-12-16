% Copyright (c) 2026 Andrew Binder

classdef ScenarioConfigTest < matlab.unittest.TestCase
    % Tests for coa.sim.ScenarioConfig (eq:pf-calibrated-psd)

    methods (Test)

        function derivesDurationAndDefaultSchedule(tc)
            % Check that it derives duration and default schedule.
            config = coa.sim.ScenarioConfig('duration_s', 7200, 'time_scale', 3600, ...
                                            'measurement_count', 4, ...
                                            'final_measurement_margin_min', 20);
            tc.verifyEqual(config.duration, 2);
            % Last update 20 min before the 2 h end: every 25 min.
            tc.verifyEqual(config.measurement_times, (1:4) * 1500 / 3600, ...
                           'AbsTol', 1e-15);
        end

        function defaultSpringDamperIsCriticallyDampedAtSpinRate(tc)
            % Check that default spring damper is critically damped at spin rate.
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
            % Check that derived values follow base values.
            config = coa.sim.ScenarioConfig();
            config.time_scale = 2 * config.time_scale;

            tc.verifyEqual(config.duration, config.duration_s / config.time_scale);
            tc.verifyEqual(config.process_noise, ...
                           coa.sim.internal.estimate.calibratedProcessNoise(config));
        end

        function overridesPersistAfterBaseChanges(tc)
            % Check that overrides persist after base changes.
            spring = struct('initial_length', 1, 'stiffness', 2, 'damping', 3);
            noise = struct('tension_psd', 1);
            config = coa.sim.ScenarioConfig('spring_damper', spring, ...
                                            'measurement_times', [0.1, 0.3], ...
                                            'process_noise', noise);
            config.spin_rate = 1;
            config.measurement_count = 5;

            tc.verifyEqual(config.spring_damper, spring);
            tc.verifyEqual(config.measurement_times, [0.1, 0.3]);
            tc.verifyEqual(config.process_noise, noise);
            config.spring_damper.damping = 7;

            tc.verifyEqual(config.spring_damper.damping, 7);
        end

        function rejectsInvalidValues(tc)
            % Check that it rejects invalid values.
            tc.verifyError(@() coa.sim.ScenarioConfig('spring_damper', struct()), ...
                           'coa:sim:ScenarioConfig:MissingField');
            sigma = struct('com_position', 1);

            tc.verifyError(@() coa.sim.ScenarioConfig('initial_sigma', sigma), ...
                           'coa:sim:ScenarioConfig:MissingField');
            tc.verifyError(@() coa.sim.ScenarioConfig('measurement_times', [2, 1]), ...
                           'coa:sim:ScenarioConfig:MeasurementTimes');
            tc.verifyError(@() coa.sim.ScenarioConfig('mass_2_fraction', 1), ...
                           ?MException);
            tc.verifyError(@() coa.sim.ScenarioConfig('halo_state', zeros(5, 1)), ...
                           ?MException);
            tc.verifyError(@() coa.sim.ScenarioConfig('duration_s', 0), ?MException);
            tc.verifyError(@() coa.sim.ScenarioConfig('measurement_sensors', ...
                                                      "laser"), ...
                           'coa:meas:groups:UnknownSensor');
            tc.verifyError(@() coa.sim.ScenarioConfig('measurement_sensors', ...
                                                      strings(1, 0)), ?MException);
            tc.verifyError(@() coa.sim.ScenarioConfig('unknown_setting', 1), ...
                           ?MException);
        end

        function simFunctionsRequireScenarioConfig(tc)
            % Check that sim functions require scenario config.
            config = struct('length_scale', 1, 'time_scale', 1);

            noise_fn = @() coa.sim.internal.estimate.calibratedProcessNoise(config);
            tc.verifyError(noise_fn, ?MException);
        end

    end
end
