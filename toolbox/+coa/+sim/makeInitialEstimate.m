% Copyright (c) 2026 Andrew Binder

function [state, covariance, factor] = makeInitialEstimate(config, ephemeris)
    % MAKEINITIALESTIMATE Initial pulsating state, covariance and sampling factor.
    %   [state, covariance, factor] = coa.sim.makeInitialEstimate(config, ephemeris)
    % ephemeris is coa.sim.loadEphemeris output. The rotating-frame
    % uncertainty is transformed to pulsating coordinates.
    %   Implements eq:pf-initial-covariance (docs/derivations/pulsating_filter.tex).
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        ephemeris (1, 1) struct
    end
    import coa.sim.internal.frameScales
    import coa.sim.internal.initialCovariance
    import coa.sim.internal.makeInitialState
    state = makeInitialState(config, ephemeris);
    [rotating_covariance, rotating_factor] = initialCovariance(config);
    frame = frameScales(0, ephemeris);
    jacobian = @coa.frame.pulsatingThreeBodyJacobian;
    J = jacobian(frame.separation, frame.separation_rate);
    factor = J \ rotating_factor;
    covariance = (J \ rotating_covariance) / J';
end
