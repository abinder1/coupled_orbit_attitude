% Copyright (c) 2026 Andrew Binder

function parameters = loadEphemeris(config, config_path)
    % LOADEPHEMERIS Read the local DE440 paths and prepare the selected scenario window.
    % The JSON file at config_path wins; if it is absent, the paths come
    % from the EMFRAME_DE440_HEADER and EMFRAME_DE440_ASCII environment
    % variables.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        config_path
    end
    fields = {'EMFRAME_DE440_HEADER', 'EMFRAME_DE440_ASCII'};
    if isfile(config_path)
        settings = jsondecode(fileread(config_path));
    else
        values = cellfun(@getenv, fields, 'UniformOutput', false);
        if any(cellfun(@isempty, values))
            error('coa:sim:loadEphemeris:MissingConfig', ...
                  ['Create the local ephemeris configuration file %s ' ...
                   'or set the environment variables %s and %s.'], ...
                  config_path, fields{:});
        end
        settings = cell2struct(values(:), fields(:), 1);
    end
    if ~isstruct(settings) || ~isscalar(settings) || ...
            ~all(isfield(settings, fields))
        error('coa:sim:loadEphemeris:InvalidConfig', ...
              'Ephemeris configuration requires DE440 header and ASCII paths.');
    end
    for k = 1:numel(fields)
        value = settings.(fields{k});
        if ~ischar(value) || ~isrow(value) || isempty(strtrim(value))
            error('coa:sim:loadEphemeris:InvalidConfig', ...
                  'Ephemeris configuration field %s must be a path.', ...
                  fields{k});
        end
    end
    data = emframe.interp.readDe440Ascii(settings.EMFRAME_DE440_HEADER, ...
                                         settings.EMFRAME_DE440_ASCII);
    parameters = ...
        coa.sim.prepareEphemeris(config, data);
end
