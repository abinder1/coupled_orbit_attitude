% Copyright (c) 2026 Andrew Binder

function endpoint = makeEndpoint(kind, minutes, errors, covariance, state)
    % MAKEENDPOINT Bundle one endpoint of the Monte Carlo results.
    %   endpoint = coa.sim.internal.report.makeEndpoint(kind, minutes, errors, ...
    %       covariance, state)
    % covariance is 18x18 and state 18x1; endpoint is a 1x1 struct.
    % Final-time snapshot: errors [runs x 18] (truth - estimate), the reference
    % run's predicted covariance, and its estimate at that time. kind and
    % minutes form the label. errors stays [runs x 18] for a single run too.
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
