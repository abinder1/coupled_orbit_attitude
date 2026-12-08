% Copyright (c) 2026 Andrew Binder

function [path, log, info] = pseudoArclength(residual_fn, unknowns, epsilon, options)
    % PSEUDOARCLENGTH Continue a residual through folds with a fixed step.
    %   [path, log, info] = coa.shooting.pseudoArclength(residual_fn,
    %   unknowns, epsilon, options) uses residual_fn(z, epsilon) returning
    %   [residual, d_unknowns, d_epsilon]. The initial point must be a root.
    %   options.metric_mask selects the unknowns in the arclength metric;
    %   it defaults to all unknowns. Multipliers should be excluded.
    %   options.initial_step defaults to 0.02 and is fixed except at landing.
    %   options.target defaults to 1, max_corrector_iterations to 6,
    %   max_steps to 1000, residual_tolerance to 1e-11 and step_tolerance
    %   to 1e-10. A failed correction stops without adapting the step.
    %   options.progress_fn, if supplied, receives a struct after each attempt
    %   with attempt, epsilon, step, iterations, accepted, landing and reason.
    %   path holds accepted points, log records every attempt, and info
    %   reports convergence or the reason for stopping.
    %   Implements eq:hh-tangent and eq:hh-arclength
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        residual_fn (1, 1) function_handle
        unknowns (:, 1) double {mustBeReal, mustBeFinite, mustBeNonempty}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        options (1, 1) struct = struct()
    end

    settings = parseOptions(options, numel(unknowns));
    metric = [double(settings.metric_mask); 1];
    count = numel(unknowns);
    [residual, jacobian, partial] = evaluate(residual_fn, unknowns, epsilon);
    if norm(residual, Inf) >= settings.residual_tolerance
        error('coa:shooting:pseudoArclength:BadInitialPoint', ...
              'The initial residual must be below the residual tolerance.');
    end
    if illConditioned(jacobian)
        error('coa:shooting:pseudoArclength:BadInitialTangent', ...
              'The initial unknown Jacobian is singular or ill-conditioned.');
    end
    tangent = [-(jacobian \ partial); 1];
    tangent = normalizeTangent(tangent, metric);
    point = struct('unknowns', unknowns, 'epsilon', epsilon, 'tangent', tangent, ...
                   'step', 0, 'iterations', 0, 'turn_angle', 0);
    path = point;
    entry = struct('attempt', 0, 'step', 0, 'epsilon', epsilon, 'iterations', 0, ...
                   'residual_norm', 0, 'accepted', false, 'landing', false, ...
                   'reason', "");
    entries = repmat(entry, 0, 1);
    converged = epsilon == settings.target;
    reason = 'maximum steps reached';
    if converged
        reason = 'target reached';
    end

    for attempt = 1:settings.max_steps
        if converged
            break
        end
        previous = [unknowns; epsilon];
        step = settings.initial_step;
        predicted = previous + step * tangent;
        landing = (epsilon - settings.target) * ...
                  (predicted(end) - settings.target) <= 0 && ...
                  predicted(end) ~= epsilon;
        if landing
            step = (settings.target - epsilon) / tangent(end);
            predicted = previous + step * tangent;
        end
        [corrected, new_tangent, iterations, residual_norm, correction_reason] = ...
            correctPoint(residual_fn, previous, tangent, metric, step, ...
                         predicted, settings);
        if isempty(correction_reason) && ~landing && ...
                (epsilon - settings.target) * (corrected(end) - settings.target) <= 0
            % Curvature can move the corrected point across an un-crossed predictor.
            entry = struct('attempt', numel(entries) + 1, 'step', step, ...
                           'epsilon', predicted(end), 'iterations', iterations, ...
                           'residual_norm', residual_norm, 'accepted', false, ...
                           'landing', false, 'reason', "target crossing refinement");
            entries(end + 1, 1) = entry;
            reportProgress(settings.progress_fn, entry, corrected(end));
            fraction = (settings.target - epsilon) / (corrected(end) - epsilon);
            step = step * fraction;
            predicted = previous + step * tangent;
            [corrected, new_tangent, iterations, residual_norm, ...
             correction_reason] = correctPoint(residual_fn, previous, tangent, ...
                                               metric, step, predicted, settings);
            landing = true;
        end
        if isempty(correction_reason) && landing
            newton_options = struct('residual_tolerance', ...
                                    settings.residual_tolerance, ...
                                    'step_tolerance', settings.step_tolerance);
            newton = @coa.shooting.newtonCorrect;
            [landed, landing_info] = newton(residual_fn, corrected(1:count), ...
                                            settings.target, newton_options);
            iterations = iterations + landing_info.iterations;
            residual_norm = landing_info.final_residual;
            if landing_info.converged
                corrected = [landed; settings.target];
                [~, final_jacobian, final_partial] = ...
                    evaluate(residual_fn, landed, settings.target);
                [new_tangent, correction_reason] = ...
                    tangentAt(final_jacobian, final_partial, tangent, metric);
            else
                correction_reason = ['landing: ', landing_info.reason];
            end
        end
        accepted = isempty(correction_reason);
        entry = struct('attempt', numel(entries) + 1, 'step', step, ...
                       'epsilon', predicted(end), 'iterations', iterations, ...
                       'residual_norm', residual_norm, 'accepted', accepted, ...
                       'landing', landing, 'reason', string(correction_reason));
        entries(end + 1, 1) = entry;
        reportProgress(settings.progress_fn, entry, corrected(end));
        if ~accepted
            reason = correction_reason;
            break
        end
        turn = acos(max(-1, min(1, tangent.' * (metric .* new_tangent))));
        unknowns = corrected(1:count);
        epsilon = corrected(end);
        tangent = new_tangent;
        point = struct('unknowns', unknowns, 'epsilon', epsilon, 'tangent', tangent, ...
                       'step', step, 'iterations', iterations, 'turn_angle', turn);
        path(end + 1, 1) = point;
        if landing
            converged = true;
            reason = 'target reached';
        end
    end
    log = struct2table(entries);
    info = struct('converged', converged, 'reason', reason);
    if ~converged && nargout < 3
        warning('coa:shooting:pseudoArclength:NotConverged', '%s.', reason);
    end
end

function settings = parseOptions(options, count)
    settings = struct('metric_mask', true(count, 1), 'initial_step', 0.02, ...
                      'max_corrector_iterations', 6, 'max_steps', 1000, ...
                      'target', 1, 'residual_tolerance', 1e-11, ...
                      'step_tolerance', 1e-10, 'progress_fn', []);
    names = fieldnames(options);
    unknown = setdiff(names, fieldnames(settings));
    if ~isempty(unknown)
        error('coa:shooting:pseudoArclength:InvalidOptions', ...
              'Unknown option field(s): %s.', strjoin(unknown, ', '));
    end
    for k = 1:numel(names)
        settings.(names{k}) = options.(names{k});
    end
    validateattributes(settings.metric_mask, {'logical'}, {'size', [count, 1]}, ...
                       mfilename, 'options.metric_mask');
    positive = {'initial_step', 'residual_tolerance', 'step_tolerance'};
    for k = 1:numel(positive)
        validateattributes(settings.(positive{k}), {'double'}, ...
                           {'real', 'finite', 'scalar', 'positive'}, ...
                           mfilename, ['options.', positive{k}]);
    end
    integers = {'max_corrector_iterations', 'max_steps'};
    for k = 1:numel(integers)
        validateattributes(settings.(integers{k}), {'double'}, ...
                           {'real', 'finite', 'scalar', 'integer', 'positive'}, ...
                           mfilename, ['options.', integers{k}]);
    end
    validateattributes(settings.target, {'double'}, {'real', 'finite', 'scalar'}, ...
                       mfilename, 'options.target');
    if ~isempty(settings.progress_fn)
        validateattributes(settings.progress_fn, {'function_handle'}, {'scalar'}, ...
                           mfilename, 'options.progress_fn');
    end
end

function reportProgress(progress_fn, entry, epsilon)
    if ~isempty(progress_fn)
        entry.epsilon = epsilon;
        progress_fn(entry);
    end
end

function [residual, jacobian, partial] = evaluate(residual_fn, unknowns, epsilon)
    [residual, jacobian, partial] = residual_fn(unknowns, epsilon);
    count = numel(unknowns);
    validateattributes(residual, {'double'}, ...
                       {'real', 'finite', 'size', [count, 1]}, mfilename, 'residual');
    validateattributes(jacobian, {'double'}, ...
                       {'real', 'finite', 'size', [count, count]}, ...
                       mfilename, 'jacobian');
    validateattributes(partial, {'double'}, ...
                       {'real', 'finite', 'size', [count, 1]}, ...
                       mfilename, 'epsilon partial');
    jacobian = sparse(jacobian);
end

function [corrected, tangent, iteration, residual_norm, reason] = ...
        correctPoint(residual_fn, previous, old_tangent, metric, step, ...
                     predicted, settings)
    corrected = predicted;
    tangent = [];
    reason = 'maximum corrector iterations reached';
    count = numel(previous) - 1;
    for iteration = 0:settings.max_corrector_iterations
        [residual, jacobian, partial] = ...
            evaluate(residual_fn, corrected(1:count), corrected(end));
        arclength = (metric .* old_tangent).' * (corrected - previous) - step;
        augmented = [residual; arclength];
        residual_norm = norm(augmented, Inf);
        bordered = [jacobian, sparse(partial); sparse((metric .* old_tangent).')];
        if illConditioned(bordered)
            reason = 'singular or ill-conditioned bordered Jacobian';
            return
        end
        factor = decomposition(bordered, 'lu');
        delta = -(factor \ augmented);
        if any(~isfinite(delta))
            reason = 'nonfinite bordered correction';
            return
        end
        if residual_norm < settings.residual_tolerance && ...
                norm(delta, Inf) < settings.step_tolerance
            tangent = factor \ [zeros(count, 1); 1];
            tangent = normalizeTangent(tangent, metric);
            reason = '';
            return
        end
        if iteration == settings.max_corrector_iterations
            return
        end
        corrected = corrected + delta;
        if any(~isfinite(corrected))
            reason = 'nonfinite corrected point';
            return
        end
    end
end

function [tangent, reason] = tangentAt(jacobian, partial, previous, metric)
    bordered = [jacobian, sparse(partial); sparse((metric .* previous).')];
    tangent = [];
    reason = '';
    if illConditioned(bordered)
        reason = 'singular or ill-conditioned landing tangent';
        return
    end
    tangent = bordered \ [zeros(numel(previous) - 1, 1); 1];
    tangent = normalizeTangent(tangent, metric);
end

function tangent = normalizeTangent(tangent, metric)
    magnitude = sqrt(tangent.' * (metric .* tangent));
    if ~isfinite(magnitude) || magnitude <= 0 || any(~isfinite(tangent))
        error('coa:shooting:pseudoArclength:InvalidTangent', ...
              'The tangent has zero or nonfinite metric norm.');
    end
    tangent = tangent / magnitude;
end

function result = illConditioned(jacobian)
    condition = coa.shooting.internal.conditionEstimate(jacobian);
    result = ~isfinite(condition) || condition >= 1 / eps;
end
