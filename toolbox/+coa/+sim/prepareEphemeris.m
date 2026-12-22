% Copyright (c) 2026 Andrew Binder

function parameters = prepareEphemeris(config, data)
    % PREPAREEPHEMERIS Build the force model and scaled dynamics from DE440 data.
    %   parameters = coa.sim.prepareEphemeris(config, data)
    % data is emframe.de440.readConfigured or emframe.de440.readAscii output.
    % parameters is emframe.prepareScaledDynamics output (fields force and
    % ephemeris) for the scenario window, in config.length_scale and
    % config.time_scale units, with solver time 0 at config.ephemeris_start_et.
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
