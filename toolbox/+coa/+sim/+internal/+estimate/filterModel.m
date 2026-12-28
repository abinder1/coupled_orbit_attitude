% Copyright (c) 2026 Andrew Binder

function model = filterModel(config, parameters)
    % FILTERMODEL What the filter's rate needs, read and checked once.
    %   model = coa.sim.internal.estimate.filterModel(config, parameters)
    % returns a struct with fields tether (coa.sim.internal.truth.tetherModel),
    % process_noise (as coa.filter.processNoise takes it) and parameters, the
    % prepared dynamics. The filter feels the Earth and Moon through the frame
    % alone, so its force model lists no attractors, which spares their
    % ephemeris work.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
    end

    % Reading process_noise or the tether's settings derives them again each
    % time.
    process_noise = config.process_noise;
    coa.validate.mustBeNoisePsds(process_noise);
    tether = coa.sim.internal.truth.tetherModel(config);

    parameters.force.ids = zeros(1, 0);
    parameters.force.gm = zeros(1, 0);
    noise = struct('tension_psd', process_noise.tension_psd, ...
                   'transverse_psd', process_noise.transverse_psd, ...
                   'body_3_acceleration_psd', process_noise.body_3_acceleration_psd, ...
                   'common_acceleration_psd', process_noise.common_acceleration_psd);
    model = struct('tether', tether, 'process_noise', noise, 'parameters', parameters);
end
