% Copyright (c) 2026 Andrew Binder

function reference = tetherReference(time, config)
    % TETHERREFERENCE Spring-damper reference length, rate and gains at a time.
    %   reference = coa.sim.internal.initial.tetherReference(time, config)
    % reference is the 1x1 struct coa.tether.linearReference returns.
    % The scenario's reference grows linearly at config.tether_length_rate
    % from config.spring_damper.initial_length (coa.tether.linearReference).
    % time is nondimensional solver time; the reference is in the same
    % nondimensional length and time units (see coa.tether.linearReference).
    %   Implements eq:pf-reference-length (docs/derivations/pulsating_filter.tex).
    arguments
        time (1, 1) double
        config (1, 1) coa.sim.ScenarioConfig
    end

    spring = config.spring_damper;
    reference = coa.tether.linearReference(time, spring.initial_length, ...
                                           config.tether_length_rate, ...
                                           spring.stiffness, spring.damping);
end
