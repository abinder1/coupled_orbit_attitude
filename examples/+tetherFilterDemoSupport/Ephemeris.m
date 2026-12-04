% Copyright (c) 2026 Andrew Binder

classdef Ephemeris
    % Prepare the filter demo's fixed-scale ephemeris truth model.
    methods (Static)

        function parameters = loadParameters(config, config_path)
            % Read the local DE440 paths and prepare the selected scenario window.
            % The JSON file at config_path wins; if it is absent, the paths come
            % from the EMFRAME_DE440_HEADER and EMFRAME_DE440_ASCII environment
            % variables.
            fields = {'EMFRAME_DE440_HEADER', 'EMFRAME_DE440_ASCII'};
            if isfile(config_path)
                settings = jsondecode(fileread(config_path));
            else
                values = cellfun(@getenv, fields, 'UniformOutput', false);
                if any(cellfun(@isempty, values))
                    error('tetherFilterDemoSupport:Ephemeris:MissingConfig', ...
                          ['Create the local ephemeris configuration file %s ' ...
                           'or set the environment variables %s and %s.'], ...
                          config_path, fields{:});
                end
                settings = cell2struct(values(:), fields(:), 1);
            end
            if ~isstruct(settings) || ~isscalar(settings) || ...
                    ~all(isfield(settings, fields))
                error('tetherFilterDemoSupport:Ephemeris:InvalidConfig', ...
                      'Ephemeris configuration requires DE440 header and ASCII paths.');
            end
            for k = 1:numel(fields)
                value = settings.(fields{k});
                if ~ischar(value) || ~isrow(value) || isempty(strtrim(value))
                    error('tetherFilterDemoSupport:Ephemeris:InvalidConfig', ...
                          'Ephemeris configuration field %s must be a path.', ...
                          fields{k});
                end
            end
            data = emframe.interp.readDe440Ascii(settings.EMFRAME_DE440_HEADER, ...
                                                 settings.EMFRAME_DE440_ASCII);
            parameters = ...
                tetherFilterDemoSupport.Ephemeris.prepareParameters(config, data);
        end

        function parameters = prepareParameters(config, data)
            % Convert DE constants to a force model and prepare scaled dynamics.
            constants = emframe.interp.de440Constants(data);
            force = emframe.makeForceModel(constants);
            window = [config.ephemeris_start_et, ...
                      config.ephemeris_start_et + config.duration_s];
            % Rounding at ET magnitude can leave window(2) - window(1) just
            % under duration_s, which puts the solver's final time outside
            % the prepared window. One ulp of padding keeps it inside.
            window(2) = window(2) + eps(window(2));
            scales = struct('length', config.length_scale, 'time', config.time_scale);
            parameters = emframe.prepareScaledDynamics(data, window, force, scales);
        end

    end
end
