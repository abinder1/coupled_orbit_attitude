% Copyright (c) 2026 Andrew Binder

function x_l1 = l1Position(mu)
    % L1POSITION x of the Earth-Moon L1 point in the rotating frame.
    %   x_l1 = gnssL1Support.l1Position(mu) returns 1 - mu - gamma, the
    %   nondimensional x of L1 in the rotating frame with Earth at -mu and
    %   the Moon at 1 - mu, for the mass ratio mu. gamma, the Moon-L1
    %   distance, is the root of the collinear-point quintic (Szebehely 1967)
    %     gamma^5 - (3 - mu) gamma^4 + (3 - 2 mu) gamma^3 - mu gamma^2
    %       + 2 mu gamma - mu = 0
    %   found by Newton's method from the Hill estimate (mu / 3)^(1/3).
    %   Errors gnssL1:l1Position:NoConvergence when Newton's method has not
    %   converged after MAX_STEPS steps.
    arguments
        mu (1, 1) double {mustBePositive, mustBeLessThan(mu, 0.5)}
    end

    % Newton converges quadratically from the Hill estimate in a few steps;
    % it stops when a step is below a few eps of gamma.
    STEP_TOLERANCE = 4 * eps;
    MAX_STEPS = 50;

    gamma = (mu / 3)^(1 / 3);
    for k = 1:MAX_STEPS
        f = gamma^5 - (3 - mu) * gamma^4 + (3 - 2 * mu) * gamma^3 - ...
            mu * gamma^2 + 2 * mu * gamma - mu;
        df = 5 * gamma^4 - 4 * (3 - mu) * gamma^3 + ...
             3 * (3 - 2 * mu) * gamma^2 - 2 * mu * gamma + 2 * mu;
        step = f / df;
        gamma = gamma - step;
        if abs(step) <= STEP_TOLERANCE * gamma
            x_l1 = 1 - mu - gamma;
            return
        end
    end
    error('gnssL1:l1Position:NoConvergence', ...
          'Newton''s method for L1 did not converge in %d steps.', MAX_STEPS);
end
