% Copyright (c) 2026 Andrew Binder

function jacobian = reportingJacobian(time, config)
    % REPORTINGJACOBIAN Map from the pulsating state to fixed-scale rotating.
    %   Implements eq:pf-reporting-map (docs/derivations/pulsating_filter.tex).
    arguments
        time (1, 1) double
        config (1, 1) coa.sim.ScenarioConfig
    end
    import coa.sim.internal.frameScales
    parameters = config.ephemeris_parameters;
    frame = frameScales(time, parameters);
    map = @coa.frame.pulsatingThreeBodyJacobian;
    jacobian = map(frame.separation, frame.separation_rate);
end
