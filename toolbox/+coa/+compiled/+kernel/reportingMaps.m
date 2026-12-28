% Copyright (c) 2026 Andrew Binder

function maps = reportingMaps(times, parameters)
    % REPORTINGMAPS Maps from the pulsating state to fixed-scale rotating.
    %   maps = coa.compiled.kernel.reportingMaps(times, parameters) is
    %   18x18xN: page k is coa.sim.internal.report.reportingJacobian at
    %   times(k), nondimensional.
    count = numel(times);
    maps = zeros(18, 18, count);
    for k = 1:count
        at_epoch = coa.frame.epochParameters(parameters, times(k));
        maps(:, :, k) = coa.sim.internal.report.reportingJacobian(times(k), at_epoch);
    end
end
