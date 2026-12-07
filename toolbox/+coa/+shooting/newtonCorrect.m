% Copyright (c) 2026 Andrew Binder

function [unknowns, info] = newtonCorrect(residual_fn, unknowns, epsilon, options)
    % NEWTONCORRECT Damped fixed-epsilon Gauss-Newton KKT correction.
    %   residual_fn returns [residual, jacobian] for (unknowns, epsilon).
    %   options may specify residual_tolerance, step_tolerance and
    %   max_iterations. info records accepted residuals and failure reason.
    %   Implements eq:hh-newton (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        residual_fn (1, 1) function_handle
        unknowns (:, 1) double {mustBeReal, mustBeFinite, mustBeNonempty}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        options (1, 1) struct = struct()
    end

    allowed = {'residual_tolerance', 'step_tolerance', 'max_iterations'};
    unknown_options = setdiff(fieldnames(options), allowed);
    if ~isempty(unknown_options)
        error('coa:shooting:newtonCorrect:InvalidOptions', ...
              'Unknown option field(s): %s.', strjoin(unknown_options, ', '));
    end
    residual_tolerance = 1e-11;
    step_tolerance = 1e-10;
    max_iterations = 10;
    if isfield(options, 'residual_tolerance')
        residual_tolerance = options.residual_tolerance;
    end
    if isfield(options, 'step_tolerance')
        step_tolerance = options.step_tolerance;
    end
    if isfield(options, 'max_iterations')
        max_iterations = options.max_iterations;
    end
    validateattributes(residual_tolerance, {'double'}, ...
                       {'real', 'finite', 'scalar', 'positive'}, ...
                       mfilename, 'options.residual_tolerance');
    validateattributes(step_tolerance, {'double'}, ...
                       {'real', 'finite', 'scalar', 'positive'}, ...
                       mfilename, 'options.step_tolerance');
    validateattributes(max_iterations, {'double'}, ...
                       {'real', 'finite', 'scalar', 'integer', 'positive'}, ...
                       mfilename, 'options.max_iterations');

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
        condition = estimateCondition(jacobian);
        if ~isfinite(condition) || condition >= 1 / eps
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

        accepted = false;
        for halvings = 0:10
            candidate = unknowns + correction / 2^halvings;
            if all(isfinite(candidate))
                trial = residual_fn(candidate, epsilon);
                validateattributes(trial, {'double'}, ...
                                   {'real', 'finite', 'size', size(unknowns)}, ...
                                   mfilename, 'trial residual');
                if norm(trial, Inf) <= residual_norm
                    accepted = true;
                    break
                end
            end
        end
        if ~accepted
            reason = 'line search failed after 10 halvings';
            break
        end
        unknowns = candidate;
    end
    info = struct('iterations', iteration, ...
                  'residual_history', history(1:iteration + 1), ...
                  'converged', converged, 'reason', reason, ...
                  'final_residual', residual_norm, 'step_norm', step_norm);
end

function condition = estimateCondition(jacobian)
    % condest uses random vectors; do not alter the caller's random stream.
    state = rng;
    cleanup = onCleanup(@() rng(state));
    condition = condest(jacobian);
end
