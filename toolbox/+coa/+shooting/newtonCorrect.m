% Copyright (c) 2026 Andrew Binder

function [unknowns, info] = newtonCorrect(residual_fn, unknowns, epsilon, options)
    % NEWTONCORRECT Damped fixed-epsilon Gauss-Newton KKT correction.
    %   [unknowns, info] = coa.shooting.newtonCorrect(residual_fn, unknowns,
    %   epsilon, Name=Value) uses residual_fn returning [residual, jacobian]
    %   for (unknowns, epsilon). Name-value options (defaults in the arguments block):
    %   residual_tolerance, step_tolerance and max_iterations. unknowns is the n-by-1
    %   starting point, and residual_fn must return an n-by-1 residual and an n-by-n
    %   Jacobian. Each step halves the Newton correction up to 10 times until the
    %   residual infinity norm does not grow. Convergence needs both the residual and
    %   the step below their tolerances. info has fields iterations, residual_history
    %   (accepted residual norms), converged, reason, final_residual and step_norm.
    %   Implements eq:hh-newton (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        residual_fn (1, 1) function_handle
        unknowns (:, 1) double {mustBeReal, mustBeFinite, mustBeNonempty}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        options.residual_tolerance (1, 1) double ...
            {mustBeReal, mustBeFinite, mustBePositive} = ...
            coa.shooting.internal.defaultTolerance("residual")
        options.step_tolerance (1, 1) double ...
            {mustBeReal, mustBeFinite, mustBePositive} = ...
            coa.shooting.internal.defaultTolerance("step")
        options.max_iterations (1, 1) double {mustBeInteger, mustBePositive} = 10
    end

    residual_tolerance = options.residual_tolerance;
    step_tolerance = options.step_tolerance;
    max_iterations = options.max_iterations;

    history = nan(max_iterations + 1, 1);
    converged = false;
    reason = 'maximum iterations reached';
    step_norm = Inf;
    for iteration = 0:max_iterations
        [residual, jacobian] = residual_fn(unknowns, epsilon);
        validateattributes(residual, {'double'}, ...
                           {'real', 'finite', 'size', size(unknowns)}, ...
                           mfilename, 'residual');
        unknown_count = numel(unknowns);
        jacobian_size = [unknown_count, unknown_count];
        validateattributes(jacobian, {'double'}, ...
                           {'real', 'finite', 'size', jacobian_size}, ...
                           mfilename, 'jacobian');

        residual_norm = norm(residual, Inf);
        history(iteration + 1) = residual_norm;
        if coa.shooting.internal.illConditioned(jacobian)
            reason = 'singular or ill-conditioned Newton Jacobian';
            break
        end

        correction = -(jacobian \ residual);
        step_norm = norm(correction, Inf);
        if ~isfinite(step_norm)
            reason = 'nonfinite Newton correction';
            break
        end
        if residual_norm < residual_tolerance && step_norm < step_tolerance
            converged = true;
            reason = 'converged';
            break
        end
        if iteration == max_iterations
            break
        end

        [candidate, accepted] = lineSearch(residual_fn, unknowns, correction, ...
                                           epsilon, residual_norm);
        if ~accepted
            reason = sprintf('line search failed after %d halvings', maxHalvings());
            break
        end
        unknowns = candidate;
    end

    info = struct('iterations', iteration, ...
                  'residual_history', history(1:iteration + 1), ...
                  'converged', converged, 'reason', reason, ...
                  'final_residual', residual_norm, 'step_norm', step_norm);
end

function [candidate, accepted] = lineSearch(residual_fn, unknowns, correction, ...
                                            epsilon, residual_norm)
    % Backtracking line search: accept the first of up to maxHalvings()
    % halvings of the Newton correction that does not increase the residual
    % infinity norm.
    accepted = false;
    for halvings = 0:maxHalvings()
        candidate = unknowns + correction / 2^halvings;
        if all(isfinite(candidate))
            trial = residual_fn(candidate, epsilon);
            validateattributes(trial, {'double'}, ...
                               {'real', 'finite', 'size', size(unknowns)}, ...
                               mfilename, 'trial residual');
            if norm(trial, Inf) <= residual_norm
                accepted = true;
                return
            end
        end
    end
end

function count = maxHalvings()
    % Most halvings of a Newton correction the line search tries before it
    % reports failure (the help and the failure reason state this count).
    count = 10;
end
