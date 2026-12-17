% Copyright (c) 2026 Andrew Binder

function endpoint = makeEndpoint(kind, minutes, errors, covariance, state)
    % MAKEENDPOINT Bundle one endpoint of the Monte Carlo results.
    % Final-time snapshot: errors [runs x 18] (truth - estimate), the reference
    % run's predicted covariance, and its estimate at that time. kind and
    % minutes form the label. errors is 18x1 when there is one run.
    arguments
        kind (1, :) char
        minutes (1, 1) double
        errors double
        covariance (18, 18) double
        state (18, 1) double
    end

    endpoint = struct('label', sprintf('t = %.0f min (%s)', minutes, kind), ...
                      'errors', errors, 'covariance', covariance, ...
                      'reference_state', state);
end
