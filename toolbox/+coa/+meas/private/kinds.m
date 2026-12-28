% Copyright (c) 2026 Andrew Binder

function numbers = kinds()
    % KINDS Number that stands for each measurement model in a plan.
    %   numbers = kinds() has one field per function of coa.meas that
    %   models one observation. coa.meas.plan writes these numbers and
    %   coa.meas.evaluatePlan reads them.
    numbers = struct('angles', 1, 'angularSize', 2, 'range', 3, 'rangeRate', 4, ...
                     'pnt', 5);
end
