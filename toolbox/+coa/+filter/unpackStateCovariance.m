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

    state_length = coa.util.stateLength();
    state = packed(1:state_length);
    covariance = reshape(packed(state_length + 1:end), [state_length, state_length]);
    covariance = (covariance + covariance') / 2;
end
