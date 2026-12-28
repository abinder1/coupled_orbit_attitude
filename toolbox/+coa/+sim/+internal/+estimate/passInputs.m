% Copyright (c) 2026 Andrew Binder

function inputs = passInputs(scenario, config, parameters, sample_count)
    % PASSINPUTS The numbers every filter pass over a scenario shares.
    %   inputs = coa.sim.internal.estimate.passInputs(scenario, config, ...
    %       parameters, sample_count) returns the struct that
    %   coa.compiled.kernel.filterPass and filterTrials take, with fields
    %     times           1xK measurement times
    %     duration        end of the scenario
    %     max_iterations  of one update
    %     sample_count    samples kept per segment, 2 or more
    %     truth_states    18xK pulsating truth at the measurement times
    %     model           coa.sim.internal.estimate.filterModel output
    %     plan            coa.meas.plan output with its noise
    arguments
        scenario (1, 1) struct
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
        sample_count (1, 1) double {mustBeInteger, ...
                                    mustBeGreaterThanOrEqual(sample_count, 2)}
    end

    % Sensor noise in the configuration's length and speed units.
    speed_scale = config.length_scale / config.time_scale;
    covariances = coa.meas.covariances(config.length_scale, speed_scale);
    times = config.measurement_times;
    model = coa.sim.internal.estimate.filterModel(config, parameters);
    inputs = struct('times', times, 'duration', config.duration, ...
                    'max_iterations', config.ekf_iterations, ...
                    'sample_count', sample_count, ...
                    'truth_states', deval(scenario.truth_solution, times), ...
                    'model', model, ...
                    'plan', coa.meas.plan(config.measurement_sensors, covariances));
end
