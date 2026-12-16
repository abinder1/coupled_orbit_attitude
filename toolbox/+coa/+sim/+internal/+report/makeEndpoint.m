% Copyright (c) 2026 Andrew Binder

function endpoint = makeEndpoint(kind, minutes, errors, covariance, state)
    % MAKEENDPOINT Bundle one endpoint of the Monte Carlo results.
    % Final-time snapshot: errors [runs x 18] (truth - estimate), the reference
    % run's predicted covariance, and its estimate at that time. kind and
    % minutes form the label.
    endpoint = struct('label', sprintf('t = %.0f min (%s)', minutes, kind), ...
                      'errors', errors, 'covariance', covariance, ...
                      'reference_state', state);
end
