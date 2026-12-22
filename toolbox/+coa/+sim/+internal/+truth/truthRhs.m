% Copyright (c) 2026 Andrew Binder

function derivative = truthRhs(time, state, config, parameters)
    % TRUTHRHS Ephemeris tether truth rate in pulsating coordinates.
    %   derivative = coa.sim.internal.truth.truthRhs(time, state, config, ...
    %       parameters)
    % Same tether model as the filter, but each body feels the full DE440
    % ephemeris gravity, not only the Earth's and Moon's. state is the 18x1
    % pulsating state [rho1; rho2; rho3; v1; v2; v3] at nondimensional time;
    % derivative is its 18x1 rate per solver time.
    arguments
        time (1, 1) double
        state (18, 1) double
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
    end

    frame = coa.frame.scales(time, parameters);
    reference = coa.sim.internal.initial.tetherReference(time, config);
    free = @(t, x) coa.orbit.ephemerisPulsatingAcceleration(t, x, parameters);
    rhs = @coa.tether.threeBodyRhs;
    derivative = rhs(time, state, config.mass_2_fraction, frame, reference, free);
end
