% Copyright (c) 2026 Andrew Binder

function parameters = prepareEphemeris(config, data)
    % PREPAREEPHEMERIS Build the force model and scaled dynamics from DE440 data.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        data (1, 1) struct
    end
    constants = emframe.de440.constants(data);
    force = emframe.makeForceModel(constants);
    window = [config.ephemeris_start_et, ...
              config.ephemeris_start_et + config.duration_s];
    % emframe pads window(2) by one ulp, so the solver's final time
    % duration stays inside the prepared window despite ET rounding.
    scales = struct('length', config.length_scale, 'time', config.time_scale);
    parameters = emframe.prepareScaledDynamics(data, window, force, scales);
end
