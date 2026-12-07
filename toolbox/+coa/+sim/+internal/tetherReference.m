% Copyright (c) 2026 Andrew Binder

function reference = tetherReference(time, config)
    % TETHERREFERENCE Spring-damper reference length, rate and gains at a time.
    % The reference length grows linearly at tether_length_rate, so its
    % acceleration is zero.
    %   Implements eq:pf-reference-length (docs/derivations/pulsating_filter.tex).
    spring = config.spring_damper;
    reference = struct('length', spring.initial_length + ...
                       time * config.tether_length_rate, ...
                       'rate', config.tether_length_rate, ...
                       'acceleration', 0, 'stiffness', spring.stiffness, ...
                       'damping', spring.damping);
end
