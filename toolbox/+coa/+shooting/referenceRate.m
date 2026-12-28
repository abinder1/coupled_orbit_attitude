% Copyright (c) 2026 Andrew Binder

function derivative = referenceRate(time, augmented, parameters)
    % REFERENCERATE Rate of the CR3BP reference and of its Kepler time.
    %   derivative = coa.shooting.referenceRate(time, augmented, parameters)
    %   returns the 7x1 rate of augmented = [rho; v; Kepler time] under the
    %   epsilon = 0 dynamics of coa.shooting.homotopyRhs, which do not use the
    %   ephemeris's gravity, only its frame. Kepler time grows at the frame's
    %   Kepler rate.
    %   Implements eq:hh-reference (docs/derivations/ephemeris_halo_homotopy.tex).
    moon_only = parameters;
    moon_only.force.ids = zeros(1, 0);
    moon_only.force.gm = zeros(1, 0);
    at_epoch = coa.frame.epochParameters(moon_only, time);
    frame = coa.frame.scales(time, at_epoch);
    state = augmented(1:6);
    acceleration = coa.orbit.pulsatingCr3bp(state, frame.mu, frame.rate, ...
                                            frame.rate_dot);
    derivative = [state(4:6); acceleration; frame.rate];
end
