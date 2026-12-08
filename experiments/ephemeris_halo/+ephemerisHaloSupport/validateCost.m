% Copyright (c) 2026 Andrew Binder

function cost = validateCost(result, reference, limit)
    % VALIDATECOST Check the weighted cost of every accepted path point.
    %   cost = ephemerisHaloSupport.validateCost(result, reference, limit)
    %   returns the path values, maximum, final value and whether all meet
    %   the specified limit. Rejected predictors are not accepted solutions.
    arguments
        result (1, 1) struct
        reference (1, 1) struct
        limit (1, 1) double {mustBeFinite, mustBePositive}
    end
    variables = coa.shooting.packVariables(reference);
    unknowns = [result.path.unknowns];
    displacement = unknowns(1:numel(variables), :) - variables;
    values = sum(displacement .* (result.options.weights * displacement), 1) / 2;
    if any(~isfinite(values))
        error('ephemerisHaloSupport:validateCost:NonfiniteCost', ...
              'The weighted path cost must be finite.');
    end
    cost = struct('path', values, 'maximum', max(values), 'final', values(end), ...
                  'limit', limit, 'passed', all(values <= limit));
end
