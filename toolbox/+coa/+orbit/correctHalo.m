% Copyright (c) 2026 Andrew Binder

function [state_0, period, info] = correctHalo(guess, period_guess, mu, options)
    % CORRECTHALO Correct a symmetric CR3BP halo-orbit initial condition.
    %   [state_0, period, info] = coa.orbit.correctHalo(guess, period_guess,
    %   mu) fixes x_0 and corrects z_0, ydot_0, and the half-period.
    %   options may set tolerance and max_iterations.
    %   Implements eq:hh-halo-correction.
    arguments
        guess (6, 1) double {mustBeReal, mustBeFinite}
        period_guess (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        mu (1, 1) double {mustBeReal, mustBeFinite, ...
                          mustBeInRange(mu, 0, 1, 'exclusive')}
        options (1, 1) struct = struct()
    end

    [tolerance, max_iterations] = parseOptions(options);
    state_0 = [guess(1); 0; guess(3); 0; guess(5); 0];
    half_period = period_guess / 2;
    solver_options = odeset('AbsTol', 1e-13, 'RelTol', 1e-13);
    residual_history = nan(max_iterations + 1, 1);
    residual_norm = Inf;

    for iteration = 0:max_iterations
        augmented_initial = [state_0; reshape(eye(6), [], 1)];
        solution = ode113(@(time, augmented) ...
                          stateAndStmDerivative(time, augmented, mu), ...
                          [0, half_period], augmented_initial, solver_options);
        augmented_final = solution.y(:, end);
        state_half = augmented_final(1:6);
        stm_half = reshape(augmented_final(7:end), 6, 6);
        residual = state_half([2, 4, 6]);
        residual_norm = norm(residual, Inf);
        residual_history(iteration + 1) = residual_norm;

        if residual_norm <= tolerance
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

        [acceleration, da_dp, da_dv] = coa.orbit.cr3bp(state_half, mu);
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

function [tolerance, max_iterations] = parseOptions(options)
    allowed = {'tolerance', 'max_iterations'};
    unknown = setdiff(fieldnames(options), allowed);
    if ~isempty(unknown)
        error('coa:orbit:correctHalo:InvalidOptions', ...
              'Unknown option field(s): %s.', strjoin(unknown, ', '));
    end

    tolerance = 1e-12;
    if isfield(options, 'tolerance')
        tolerance = options.tolerance;
    end
    validateattributes(tolerance, {'double'}, ...
                       {'real', 'finite', 'scalar', 'positive'}, ...
                       mfilename, 'options.tolerance');

    max_iterations = 20;
    if isfield(options, 'max_iterations')
        max_iterations = options.max_iterations;
    end
    validateattributes(max_iterations, {'double'}, ...
                       {'real', 'finite', 'scalar', 'integer', 'positive'}, ...
                       mfilename, 'options.max_iterations');
end

function derivative = stateAndStmDerivative(~, augmented, mu)
    state = augmented(1:6);
    stm = reshape(augmented(7:end), 6, 6);
    [acceleration, da_dp, da_dv] = coa.orbit.cr3bp(state, mu);
    system_matrix = [zeros(3), eye(3); da_dp, da_dv];
    derivative = [state(4:6); acceleration; ...
                  reshape(system_matrix * stm, [], 1)];
end
