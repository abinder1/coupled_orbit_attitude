% Copyright (c) 2026 Andrew Binder

function [derivative, jacobian, d_depsilon] = ...
        homotopyDynamics(time, state, epsilon, parameters)
    % HOMOTOPYDYNAMICS Blend Kepler-rate CR3BP and ephemeris dynamics.
    %   [derivative, jacobian, d_depsilon] = coa.shooting.homotopyDynamics(
    %   time, state, epsilon, parameters) evaluates the blended derivative
    %   (1 - epsilon) * f_CR3BP + epsilon * f_ephemeris of the 6-by-1
    %   pulsating state [rho; v], its 6-by-6 state Jacobian and its 6-by-1
    %   epsilon partial f_ephemeris - f_CR3BP. Time and state use the units of
    %   parameters (prepared emframe dynamics); epsilon may extend beyond
    %   [0, 1], which the continuation corrector uses near the target.
    %   Implements eq:hh-dynamics, eq:hh-jacobian
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        time (1, 1) double {mustBeReal, mustBeFinite}
        state (6, 1) double {mustBeReal, mustBeFinite}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        parameters (1, 1) struct
    end

    % The CR3BP end uses the instantaneous Kepler rate and mass ratio, so it
    % shares the ephemeris frame's time scaling.
    frame = coa.frame.scales(time, parameters);
    mu = frame.mu;
    if nargout > 1
        [cr3bp_acceleration, cr3bp_rho, cr3bp_v] = ...
            coa.orbit.pulsatingCr3bp(state, mu, frame.rate, frame.rate_dot);
    else
        cr3bp_acceleration = ...
            coa.orbit.pulsatingCr3bp(state, mu, frame.rate, frame.rate_dot);
    end

    cr3bp_derivative = [state(4:6); cr3bp_acceleration];
    ephemeris_derivative = ...
        emframe.dynamics.pulsatingRotating(time, state, parameters);
    derivative = (1 - epsilon) * cr3bp_derivative + epsilon * ephemeris_derivative;

    if nargout > 1
        % Both models share d(rho)/dt = v, so only the acceleration rows blend.
        [ephemeris_rho, ephemeris_v] = ...
            coa.orbit.ephemerisPulsatingJacobian(time, state, parameters);
        jacobian = [zeros(3), eye(3); ...
                    (1 - epsilon) * cr3bp_rho + epsilon * ephemeris_rho, ...
                    (1 - epsilon) * cr3bp_v + epsilon * ephemeris_v];
        d_depsilon = ephemeris_derivative - cr3bp_derivative;
    end
end
