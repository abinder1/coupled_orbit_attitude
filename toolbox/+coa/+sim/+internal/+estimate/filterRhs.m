% Copyright (c) 2026 Andrew Binder

function derivative = filterRhs(time, packed, config, parameters, ...
                                process_noise)
    % FILTERRHS State and covariance rate of the filter's Earth-Moon model.
    %   derivative = coa.sim.internal.estimate.filterRhs(time, packed, ...
    %       config, parameters, process_noise)
    % The filter keeps only the Earth's and Moon's point-mass gravity, exact in
    % the ephemeris Earth-Moon frame; truth adds the other attractors.
    % packed is [x; P(:)], pulsating, at nondimensional time. process_noise
    % holds the PSDs coa.filter.stateCovarianceRhs takes, in fixed-scaled
    % solver units. derivative is the 342x1 rate of packed per solver time.
    arguments
        time (1, 1) double
        packed (342, 1) double
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
        process_noise (1, 1) struct
    end

    frame = coa.frame.scales(time, parameters);

    free = @(~, x) coa.orbit.pulsatingEarthMoon(x, frame);
    rhs = @coa.filter.stateCovarianceRhs;
    derivative = rhs(time, packed, config.mass_2_fraction, frame, ...
                     coa.sim.internal.initial.tetherReference(time, config), ...
                     free, process_noise);
end
