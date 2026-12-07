% Copyright (c) 2026 Andrew Binder

function [state, covariance] = unpackStateCovariance(packed)
    % UNPACKSTATECOVARIANCE Split a packed vector into state and covariance.
    %   [state, covariance] = coa.filter.unpackStateCovariance(packed)
    % packed is [state; covariance(:)] as built by
    % coa.filter.packStateCovariance. The covariance is symmetrized to remove
    % integration roundoff.
    arguments
        packed (342, 1) double
    end

    state = packed(1:18);
    covariance = reshape(packed(19:end), [18, 18]);
    covariance = (covariance + covariance') / 2;
end
