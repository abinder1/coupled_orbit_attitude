% Copyright (c) 2026 Andrew Binder

function [covariance, factor] = initialCovariance(config)
    % INITIALCOVARIANCE Fixed-scale rotating initial covariance and sampling factor.
    % Converts config.initial_sigma (km and m/s) to nondimensional units and
    % returns coa.filter.tetherInitialCovariance output.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
    end

    sigma = config.initial_sigma;
    for field = ["com_position", "relative_position", "payload_position"]
        sigma.(field) = sigma.(field) / config.length_scale;
    end

    % m/s -> km/s, then divide by the speed unit length_scale / time_scale.
    for field = ["com_velocity", "relative_velocity", "payload_velocity"]
        sigma.(field) = sigma.(field) / 1000 * ...
                        config.time_scale / config.length_scale;
    end

    [covariance, factor] = ...
        coa.filter.tetherInitialCovariance(config.mass_2_fraction, sigma);
end
