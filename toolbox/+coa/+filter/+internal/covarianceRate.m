% Copyright (c) 2026 Andrew Binder

function rate = covarianceRate(covariance, jacobian, noise, separation)
    % COVARIANCERATE Rate of the pulsating covariance, inputs unchecked.
    %   rate = coa.filter.internal.covarianceRate(covariance, jacobian, ...
    %       noise, separation)
    % returns the 18x18 rate per solver time of the symmetric 18x18
    % covariance, for the state Jacobian of coa.tether.threeBodyRhs, the
    % rotating noise covariance of coa.filter.processNoise and the
    % Earth-Moon separation.
    %   Implements eq:pf-covariance-propagation, eq:pf-covariance-propagation-physical,
    %   eq:pf-velocity-noise-transform (docs/derivations/pulsating_filter.tex).

    % P = P', so P F' is the transpose of F P. The noise is defined on the
    % rotating state; it drives velocities only, so mapping it to pulsating
    % coordinates just divides it by the squared separation.
    spread = jacobian * covariance;
    rate = spread + spread' + noise / separation^2;
end
