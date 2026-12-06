% Copyright (c) 2026 Andrew Binder

function jacobian = reportingJacobian(time, config)
    % REPORTINGJACOBIAN Map from the pulsating state to fixed-scale rotating.
    import coa.sim.*
    parameters = config.ephemeris_parameters;
    frame = frameScales(time, parameters);
    map = @coa.frame.pulsatingThreeBodyJacobian;
    jacobian = map(frame.separation, frame.separation_rate, frame.rate);
end
