% Copyright (c) 2026 Andrew Binder

function [covariance, factor] = initialCovariance(config)
    % INITIALCOVARIANCE Fixed-scale rotating initial covariance and sampling factor.
    %   [covariance, factor] = coa.sim.internal.initial.initialCovariance(config)
    % covariance and factor are 18x18, with covariance = factor * factor'.
    % Converts config.initial_sigma (km and m/s) to nondimensional units and
    % returns coa.filter.tetherInitialCovariance output.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
    end

    sigma = config.initial_sigma;
    fields = coa.filter.initialSigmaFields();
    for field = fields(endsWith(fields, "_position"))
        sigma.(field) = sigma.(field) / config.length_scale;
    end

    % m/s -> km/s, then divide by the speed unit length_scale / time_scale.
    for field = fields(endsWith(fields, "_velocity"))
        sigma.(field) = sigma.(field) / coa.util.metersPerKilometer() * ...
                        config.time_scale / config.length_scale;
    end

    [covariance, factor] = ...
        coa.filter.tetherInitialCovariance(config.mass_2_fraction, sigma);
end
