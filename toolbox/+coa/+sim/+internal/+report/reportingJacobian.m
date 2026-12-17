% Copyright (c) 2026 Andrew Binder

function jacobian = reportingJacobian(time, parameters)
    % REPORTINGJACOBIAN Map from the pulsating state to fixed-scale rotating.
    %   Implements eq:pf-reporting-map (docs/derivations/pulsating_filter.tex).
    arguments
        time (1, 1) double
        parameters (1, 1) struct
    end

    frame = coa.frame.scales(time, parameters);
    map = @coa.frame.pulsatingThreeBodyJacobian;
    jacobian = map(frame.separation, frame.separation_rate);
end
