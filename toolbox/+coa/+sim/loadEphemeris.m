% Copyright (c) 2026 Andrew Binder

function parameters = loadEphemeris(config, config_path)
    % LOADEPHEMERIS Read the local DE440 files and prepare the scenario window.
    %   parameters = coa.sim.loadEphemeris(config, config_path)
    % Reads the files with emframe.de440.readConfigured (the JSON file at
    % config_path wins over the EMFRAME_DE440_HEADER and EMFRAME_DE440_ASCII
    % environment variables) and returns coa.sim.prepareEphemeris output, the
    % parameters argument of makeInitialEstimate, propagateScenario, runFilter,
    % runMonteCarlo and reportingStates.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        config_path (1, 1) string
    end

    data = emframe.de440.readConfigured(config_path);
    parameters = coa.sim.prepareEphemeris(config, data);
end
