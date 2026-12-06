% Copyright (c) 2026 Andrew Binder

function [state, covariance, factor] = makeInitialEstimate(config)
    % MAKEINITIALESTIMATE Initial pulsating state, covariance and sampling factor.
    % The rotating-frame uncertainty is transformed to pulsating coordinates.
    arguments
        config (1, 1) coa.sim.ScenarioConfig
    end
    import coa.sim.*
    import coa.sim.internal.*
    state = makeInitialState(config);
    [rotating_covariance, rotating_factor] = initialCovariance(config);
    frame = frameScales(0, config.ephemeris_parameters);
    jacobian = @coa.frame.pulsatingThreeBodyJacobian;
    J = jacobian(frame.separation, frame.separation_rate);
    factor = J \ rotating_factor;
    covariance = (J \ rotating_covariance) / J';
end
