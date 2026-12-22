% Copyright (c) 2026 Andrew Binder

function [state_0, period, info] = correctHalo(guess, period_guess, mu, options)
    % CORRECTHALO Correct a symmetric CR3BP halo-orbit initial condition.
    %   [state_0, period, info] = coa.orbit.correctHalo(guess, period_guess,
    %   mu) corrects the rotating CR3BP guess [r; v] (nondimensional) and its
    %   period guess: it keeps x_0, zeroes y_0, xdot_0 and zdot_0, and corrects
    %   z_0, ydot_0 and the half-period until y, xdot and zdot vanish at the
    %   half-period (infinity norm at most tolerance). It returns the 6-by-1
    %   corrected state_0, the full period, and info with iterations,
    %   final_residual and residual_history. Errors if it does not converge,
    %   and if it converges to an equilibrium point or to two, three or four
    %   times around the orbit, which meet the same condition.
    %   [...] = coa.orbit.correctHalo(..., Name=Value) sets tolerance
    %   (default 1e-12) and max_iterations (default 20).
    %   Implements eq:hh-halo-correction
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        guess (6, 1) double {mustBeReal, mustBeFinite}
        period_guess (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        mu (1, 1) double {mustBeReal, mustBeFinite, ...
                          mustBeInRange(mu, 0, 1, 'exclusive')}
        options.tolerance (1, 1) double {mustBeFinite, mustBePositive} = 1e-12
        options.max_iterations (1, 1) double {mustBeInteger, mustBePositive} = 20
    end

    tolerance = options.tolerance;
    max_iterations = options.max_iterations;

    % A symmetric halo crosses the xz-plane perpendicularly: start with
    % y = xdot = zdot = 0 and drive the same three components to zero at the
    % half-period crossing.
    state_0 = [guess(1); 0; guess(3); 0; guess(5); 0];
    half_period = period_guess / 2;
    residual_history = nan(max_iterations + 1, 1);
    residual_norm = Inf;

    for iteration = 0:max_iterations
        [state_half, stm_half, arc] = propagateHalfPeriod(state_0, half_period, mu);
        residual = state_half([2, 4, 6]);
        residual_norm = norm(residual, Inf);
        residual_history(iteration + 1) = residual_norm;

        if residual_norm <= tolerance
            checkOneRevolution(state_0, half_period, arc);
            info = struct('iterations', iteration, ...
                          'final_residual', residual_norm, ...
                          'residual_history', ...
                          residual_history(1:iteration + 1));
            period = 2 * half_period;
            return
        end
        if iteration == max_iterations
            break
        end

        % Differential correction: the free variables are z_0, ydot_0 and the
        % half-period; the last column is the flow at the crossing.
        acceleration = coa.orbit.cr3bp(state_half, mu);
        flow = [state_half(4:6); acceleration];
        jacobian = [stm_half([2, 4, 6], [3, 5]), flow([2, 4, 6])];
        if any(~isfinite(jacobian(:))) || rcond(jacobian) <= eps
            error('coa:orbit:correctHalo:NotConverged', ...
                  'The correction Jacobian is singular or nonfinite.');
        end

        correction = -(jacobian \ residual);
        state_0([3, 5]) = state_0([3, 5]) + correction(1:2);
        half_period = half_period + correction(3);
        if ~isfinite(half_period) || half_period <= 0
            error('coa:orbit:correctHalo:NotConverged', ...
                  'The Newton correction produced a nonpositive half-period.');
        end
    end

    error('coa:orbit:correctHalo:NotConverged', ...
          'Correction did not converge in %d iterations; residual is %.3g.', ...
          max_iterations, residual_norm);
end

function checkOneRevolution(state_0, half_period, arc)
    % CHECKONEREVOLUTION Reject a solution that is back at its start too early.
    %   A symmetric orbit is at its opposite crossing at the half-period. Twice
    %   (or four times) around, and an equilibrium point, are back at state_0
    %   by then, and three times around at two thirds of it. Guesses of five or
    %   more periods do not converge from the halo seed. arc is the ode113
    %   solution over half_period.
    % Smaller than any orbit of interest (1e-7 is 38 m at the Moon's distance)
    % and far above the 2e-9 at which four times around the halo closes.
    RETURN_TOLERANCE = 1e-7;
    early_states = deval(arc, half_period * [2 / 3, 1], 1:6);
    if any(vecnorm(early_states - state_0, Inf, 1) <= RETURN_TOLERANCE)
        error('coa:orbit:correctHalo:NotOneRevolution', ...
              ['The correction converged to an equilibrium point or to several ' ...
               'revolutions in the period %.6g; change the guess or its period.'], ...
              2 * half_period);
    end
end

function [state_half, stm_half, arc] = propagateHalfPeriod(state_0, half_period, mu)
    % PROPAGATEHALFPERIOD CR3BP state and 6x6 STM at the half-period.
    %   state_0 is the 6-by-1 rotating initial state; returns the state and
    %   state transition matrix after half_period (nondimensional), and the
    %   ode113 solution of [state; STM(:)], arc.
    % The half-period residual can fall no lower than the integration error,
    % so integrate a decade below the default 1e-12 residual tolerance.
    integration_tolerance = 1e-13;
    solver_options = odeset('AbsTol', integration_tolerance, ...
                            'RelTol', integration_tolerance);
    augmented_initial = [state_0; reshape(eye(6), [], 1)];
    arc = ode113(@(time, augmented) ...
                 stateAndStmDerivative(time, augmented, mu), ...
                 [0, half_period], augmented_initial, solver_options);
    augmented_final = arc.y(:, end);
    state_half = augmented_final(1:6);
    stm_half = reshape(augmented_final(7:end), 6, 6);
end

function derivative = stateAndStmDerivative(~, augmented, mu)
    % STATEANDSTMDERIVATIVE Rate of [state; STM(:)] in the CR3BP.
    state = augmented(1:6);
    stm = reshape(augmented(7:end), 6, 6);
    [acceleration, da_dp, da_dv] = coa.orbit.cr3bp(state, mu);
    system_matrix = [zeros(3), eye(3); da_dp, da_dv];
    derivative = [state(4:6); acceleration; ...
                  reshape(system_matrix * stm, [], 1)];
end
