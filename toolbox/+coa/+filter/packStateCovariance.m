% Copyright (c) 2026 Andrew Binder

function packed = packStateCovariance(state, covariance)
    % PACKSTATECOVARIANCE Stack a state and its covariance for propagation.
    %   packed = coa.filter.packStateCovariance(state, covariance)
    % packed is [state; covariance(:)], the 342-element vector that
    % coa.filter.stateCovarianceRhs integrates. coa.filter.unpackStateCovariance is
    % the inverse.
    arguments
        state (18, 1) double
        covariance (18, 18) double
    end

    packed = [state; covariance(:)];
end
