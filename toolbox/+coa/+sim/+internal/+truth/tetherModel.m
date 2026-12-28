% Copyright (c) 2026 Andrew Binder

function tether = tetherModel(config)
    % TETHERMODEL The scenario's tether settings as plain numbers.
    %   tether = coa.sim.internal.truth.tetherModel(config) returns a struct with
    %   fields eta (the body 2 mass fraction) and start (the reference of
    %   coa.sim.internal.initial.tetherReference at time 0). Reading them from
    %   config derives them again each time, so rates take this instead. The
    %   reference is checked over [0, config.duration]; the rates check nothing.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
    end
    % The reference length is linear, so its ends bound it.
    start = coa.sim.internal.initial.tetherReference(0, config);
    coa.validate.mustBeRadialReference(start);
    at_end = coa.sim.internal.initial.tetherReference(config.duration, config);
    coa.validate.mustBeRadialReference(at_end);
    tether = struct('eta', config.mass_2_fraction, 'start', start);
end
