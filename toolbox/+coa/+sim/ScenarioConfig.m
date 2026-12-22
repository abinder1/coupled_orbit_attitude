% Copyright (c) 2026 Andrew Binder

classdef ScenarioConfig
    % SCENARIOCONFIG Validated scenario, tether, and filter settings for coa.sim.
    %   config = coa.sim.ScenarioConfig() returns the four-hour Earth-Moon
    %   halo rendezvous scenario used by the filter experiments.
    %   config = coa.sim.ScenarioConfig('name', value, ...) overrides any
    %   settable property, e.g. ScenarioConfig('duration_s', 3600).
    %
    %   duration, measurement_times, spring_damper, and process_noise are
    %   derived from the other properties unless set explicitly; setting
    %   one stores an override that later changes to the base values do
    %   not affect. The DE440 dynamics are not part of the configuration:
    %   coa.sim.loadEphemeris returns them for the functions that need them.

    properties
        % Ephemeris epoch at scenario time 0, ET/TDB [s] (2026-12-11 apogee).
        ephemeris_start_et (1, 1) double {mustBeFinite} = 850243598.7593319
        % Earth-Moon length unit [km].
        length_scale (1, 1) double {mustBePositive, mustBeFinite} = 384400
        % Earth-Moon time unit [s].
        time_scale (1, 1) double {mustBePositive, mustBeFinite} = 375190.258892627
        % Scenario length, ending at payload rendezvous [s].
        duration_s (1, 1) double {mustBePositive, mustBeFinite} = ...
            4 * coa.util.secondsPerHour()

        % Initial tether length [km].
        tether_length_km (1, 1) double {mustBePositive, mustBeFinite} = 200
        % Initial inertial tether spin rate [rad/s].
        spin_rate (1, 1) double {mustBeFinite} = ...
            2 * pi / (55 * coa.util.secondsPerMinute())
        % Body 2 (catch mechanism) share of the tether mass [-].
        mass_2_fraction (1, 1) double {mustBeInRange(mass_2_fraction, 0, 1, ...
                                                     'exclusive')} = 0.5
        % Commanded tether length rate [nondimensional length/time].
        tether_length_rate (1, 1) double {mustBeFinite} = 0
        % Initial unit direction from body 2 toward body 1 (from the center
        % of mass toward body 1), rotating axes [-].
        tether_direction (3, 1) double {mustBeUnitVector} = [1; 0; 0]
        % Tether center-of-mass state at scenario time 0, CR3BP rotating
        % [nondimensional].
        halo_state (6, 1) double {mustBeFinite} = ...
            [0.831987145310294; 0; 0.12575552414079; 0; 0.239887839725451; 0]
        % CR3BP period of the halo through halo_state, the starting guess
        % for coa.orbit.correctHalo [nondimensional time].
        halo_period (1, 1) double {mustBePositive, mustBeFinite} = 2.78261469

        % Number of evenly spaced measurement updates in the default schedule.
        measurement_count (1, 1) double {mustBeInteger, mustBePositive} = 6
        % Time between the last default update and rendezvous [min].
        final_measurement_margin_min (1, 1) double {mustBeNonnegative, ...
                                                    mustBeFinite} = 30
        % Sensor groups used in updates, by name (coa.meas.sensorNames).
        measurement_sensors (1, :) string {mustBeSensorList} = coa.meas.sensorNames()
        % Maximum iterated-EKF iterations per update.
        ekf_iterations (1, 1) double {mustBeInteger, mustBePositive} = 5
        % Initial one-sigma errors: com_position, relative_position,
        % payload_position [km]; com_velocity, relative_velocity,
        % payload_velocity [m/s].
        initial_sigma (1, 1) struct {mustHaveSigmaFields} = ...
            struct('com_position', 100, 'com_velocity', 1, ...
                   'relative_position', 10 / coa.util.metersPerKilometer(), ...
                   'relative_velocity', 0.1, ...
                   'payload_position', 100, 'payload_velocity', 1)

    end

    properties (Dependent)
        % Scenario length [nondimensional time]: duration_s / time_scale.
        duration
        % Update times [nondimensional]; by default measurement_count evenly
        % spaced times ending final_measurement_margin_min before rendezvous.
        % All must lie after time 0 and no later than duration.
        measurement_times
        % Spring-damper tether model with fields initial_length,
        % stiffness, and damping [nondimensional]; by default critically
        % damped at the spin rate with the initial tether length.
        spring_damper
        % Process-noise PSDs in solver units; by default
        % coa.sim.internal.estimate.calibratedProcessNoise(config).
        process_noise
    end

    % Explicit overrides of the dependent properties; empty means derived.
    properties (Access = private)
        custom_measurement_times = []
        custom_spring_damper = []
        custom_process_noise = []
    end

    methods

        function config = ScenarioConfig(values)
            % Name-value arguments are limited to the settable properties.
            arguments
                values.?coa.sim.ScenarioConfig
            end
            for name = string(fieldnames(values))'
                config.(name) = values.(name);
            end
        end

        function value = get.duration(config)
            value = config.duration_s / config.time_scale;
        end

        function value = get.measurement_times(config)
            % The last time is checked here, not when set, because duration_s
            % may be set after the times.
            value = config.custom_measurement_times;
            if ~isempty(value) && value(end) > config.duration
                error('coa:sim:ScenarioConfig:MeasurementTimes', ...
                      ['The last measurement time, %.6g, is past the scenario ' ...
                       'end, %.6g (nondimensional).'], value(end), config.duration);
            end
            if isempty(value)
                count = config.measurement_count;
                margin_s = coa.util.secondsPerMinute() * ...
                    config.final_measurement_margin_min;
                last_s = config.duration_s - margin_s;
                if last_s <= 0
                    error('coa:sim:ScenarioConfig:MeasurementTimes', ...
                          ['The default measurement times need duration_s ' ...
                           '(%g s) longer than final_measurement_margin_min ' ...
                           '(%g min).'], config.duration_s, ...
                          config.final_measurement_margin_min);
                end

                % Evenly spaced from last_s / count to last_s, none at time 0.
                value = (1:count) * (last_s / count) / config.time_scale;
                % Rounding must not put the last one past the end.
                value(end) = last_s / config.time_scale;
            end
        end

        function config = set.measurement_times(config, value)
            arguments
                config
                value (1, :) double {mustBeFinite, mustBePositive, ...
                                     mustBeNonempty}
            end
            if any(diff(value) <= 0)
                error('coa:sim:ScenarioConfig:MeasurementTimes', ...
                      'Measurement times must be strictly increasing.');
            end
            config.custom_measurement_times = value;
        end

        function value = get.spring_damper(config)
            value = config.custom_spring_damper;
            if isempty(value)
                % k = wn^2 and c = 2 |wn| (zeta = 1), with wn the spin rate
                % in nondimensional time, negative for a spin about -z.
                natural_frequency = config.spin_rate * config.time_scale;
                value = struct('initial_length', ...
                               config.tether_length_km / config.length_scale, ...
                               'stiffness', natural_frequency^2, ...
                               'damping', 2 * abs(natural_frequency));
            end
        end

        function config = set.spring_damper(config, value)
            arguments
                config
                value (1, 1) struct {mustHaveSpringDamperFields}
            end
            config.custom_spring_damper = value;
        end

        function value = get.process_noise(config)
            value = config.custom_process_noise;
            if isempty(value)
                value = coa.sim.internal.estimate.calibratedProcessNoise(config);
            end
        end

        function config = set.process_noise(config, value)
            arguments
                config
                value (1, 1) struct
            end
            config.custom_process_noise = value;
        end

    end
end

function mustBeUnitVector(value)
    % Unit 2-norm to rounding: a direction is used as given, so any other
    % length would scale the initial tether.
    ROUNDING = 1e-12;  % far above a normalized vector's few eps
    if ~(abs(norm(value) - 1) <= ROUNDING)
        error('coa:sim:ScenarioConfig:TetherDirection', ...
              'tether_direction must be a unit vector; its norm is %.15g.', ...
              norm(value));
    end
end

function mustBeSensorList(value)
    % At least one sensor group; coa.meas.groups rejects unknown names.
    mustBeNonempty(value);
    coa.meas.groups(value);
end

function mustHaveSigmaFields(value)
    % initial_sigma needs every coa.filter.tetherInitialCovariance field.
    mustHaveFields(value, coa.filter.initialSigmaFields(), 'initial_sigma');
end

function mustHaveSpringDamperFields(value)
    % spring_damper needs the fields coa.sim.internal.initial.tetherReference reads.
    mustHaveFields(value, ["initial_length", "stiffness", "damping"], ...
                   'spring_damper');
end

function mustHaveFields(value, required, name)
    % Error listing the required fields missing from the struct value;
    % name is the property name used in the message.
    missing = required(~isfield(value, required));
    if ~isempty(missing)
        error('coa:sim:ScenarioConfig:MissingField', ...
              '%s requires the field(s) %s.', name, strjoin(missing, ', '));
    end
end
