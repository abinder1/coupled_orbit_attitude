% Copyright (c) 2026 Andrew Binder

function reference = linearReference(time, initial_length, length_rate, ...
                                     stiffness, damping)
    % LINEARREFERENCE Spring-damper reference whose length grows linearly.
    %   reference = coa.tether.linearReference(time, initial_length, ...
    %       length_rate, stiffness, damping) returns the reference struct
    %   coa.tether.pulsatingTetherAccel and coa.tether.springDamperAccel read
    %   at a scalar time: length =
    %   initial_length + length_rate * time, rate = length_rate,
    %   acceleration = 0, and the gains stiffness (1/time^2) and damping
    %   (1/time). Lengths, rates and gains share the caller's length and
    %   time units.
    %   Implements eq:pf-reference-length (docs/derivations/pulsating_filter.tex).
    arguments
        time (1, 1) double
        initial_length (1, 1) double
        length_rate (1, 1) double
        stiffness (1, 1) double
        damping (1, 1) double
    end

    reference = struct('length', initial_length + length_rate * time, ...
                       'rate', length_rate, 'acceleration', 0, ...
                       'stiffness', stiffness, 'damping', damping);
end
