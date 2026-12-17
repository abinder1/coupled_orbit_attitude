% Copyright (c) 2026 Andrew Binder

function rhs = filterDynamicsFunction(config, parameters, process_noise)
    % FILTERDYNAMICSFUNCTION Build the CR3BP filter RHS for state and covariance.
    % Pulsating coordinates, fixed-scaled solver time.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
        process_noise (1, 1) struct
    end

    rhs = @(time, packed) ...
        coa.sim.internal.estimate.filterDerivative(time, packed, config, parameters, ...
                                                   process_noise);
end
