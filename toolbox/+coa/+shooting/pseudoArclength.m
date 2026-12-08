% Copyright (c) 2026 Andrew Binder

function [path, log, info] = pseudoArclength(residual_fn, unknowns, epsilon, options)
    % PSEUDOARCLENGTH Continue a residual through folds.
    %   [path, log, info] = coa.shooting.pseudoArclength(residual_fn,
    %   unknowns, epsilon, options) uses residual_fn(z, epsilon) returning
    %   [residual, d_unknowns, d_epsilon]. The initial point must be a root.
    %   options.metric_mask selects the unknowns in the arclength metric;
    %   it defaults to all unknowns. Multipliers should be excluded.
    %   options.step_control defaults to "adaptive"; "fixed" retains a fixed
    %   options.initial_step (default 0.02) except at landing.
    %   options.target defaults to 1, max_corrector_iterations to 6,
    %   max_steps to 1000, residual_tolerance to 1e-11 and step_tolerance
    %   to 1e-10. Adaptive defaults: min_step 1e-5, max_step 0.2,
    %   target_iterations 3, nominal_angle 0.1 and max_contraction 0.5.
    %   Adaptive failures halve the step; fixed-mode failures stop.
    %   options.progress_fn, if supplied, receives a struct after each attempt
    %   with attempt, epsilon, step, iterations, accepted, landing and reason.
    %   path holds accepted points, log records every attempt, and info
    %   reports convergence or the reason for stopping.
    %   Implements eq:hh-tangent, eq:hh-arclength and eq:hh-step-control
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        residual_fn (1, 1) function_handle
        unknowns (:, 1) double {mustBeReal, mustBeFinite, mustBeNonempty}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        options (1, 1) struct = struct()
    end

    settings = parseOptions(options, numel(unknowns));
    residual_evaluations = 0;
    original_residual_fn = residual_fn;
    residual_fn = @Counted_Residual;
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
                   'reason', "", 'corrector_iterations', 0, 'omega', NaN, ...
                   'contraction', NaN, 'turn_angle', NaN, 'factor', NaN, ...
                   'diagnostic', "", 'residual_evaluations', 0);
    entries = repmat(entry, 0, 1);
    converged = epsilon == settings.target;
    reason = 'maximum steps reached';
    if converged
        reason = 'target reached';
    end
    next_step = settings.initial_step;

    for attempt = 1:settings.max_steps
        if converged
            break
        end
        previous = [unknowns; epsilon];
        evaluations_before = residual_evaluations;
        step = next_step;
        predicted = previous + step * tangent;
        landing = (epsilon - settings.target) * ...
                  (predicted(end) - settings.target) <= 0 && ...
                  predicted(end) ~= epsilon;
        if landing
            step = (settings.target - epsilon) / tangent(end);
            predicted = previous + step * tangent;
        end
        [corrected, new_tangent, iterations, residual_norm, ...
         correction_reason, stats] = ...
            correctPoint(residual_fn, previous, tangent, metric, step, ...
                         predicted, settings);
        if isempty(correction_reason) && ~landing && ...
                (epsilon - settings.target) * (corrected(end) - settings.target) <= 0
            % Curvature can move the corrected point across an un-crossed predictor.
            entry = makeEntry(numel(entries) + 1, step, predicted(end), iterations, ...
                              residual_norm, false, false, ...
                              "target crossing refinement", stats, NaN, NaN, ...
                              residual_evaluations - evaluations_before);
            entries(end + 1, 1) = entry;
            reportProgress(settings.progress_fn, entry, corrected(end));
            evaluations_before = residual_evaluations;
            fraction = (settings.target - epsilon) / (corrected(end) - epsilon);
            step = step * fraction;
            predicted = previous + step * tangent;
            [corrected, new_tangent, iterations, residual_norm, ...
             correction_reason, stats] = ...
                correctPoint(residual_fn, previous, tangent, metric, step, ...
                             predicted, settings);
            landing = true;
        end
        corrector_iterations = iterations;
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
                    tangentAt(final_jacobian, final_partial, tangent, metric, settings);
            else
                correction_reason = ['landing: ', landing_info.reason];
            end
        end
        accepted = isempty(correction_reason);
        turn = NaN;
        step_factor = NaN;
        if accepted
            cosine = tangent.' * (metric .* new_tangent);
            if ~isfinite(cosine)
                accepted = false;
                correction_reason = 'nonfinite tangent angle metric';
            else
                turn = acos(max(-1, min(1, cosine)));
            end
            if accepted && strcmp(settings.step_control, 'adaptive')
                step_control = @coa.shooting.internal.adaptiveStepFactor;
                [step_factor, diagnostic] = step_control(corrector_iterations, ...
                                                         stats.omega, turn, settings);
                stats.diagnostic = joinDiagnostic(stats.diagnostic, diagnostic);
                if step_factor >= 2
                    accepted = false;
                    correction_reason = 'adaptive step factor reached rejection limit';
                end
            end
        end
        entry = makeEntry(numel(entries) + 1, step, predicted(end), iterations, ...
                          residual_norm, accepted, landing, ...
                          string(correction_reason), ...
                          stats, turn, step_factor, ...
                          residual_evaluations - evaluations_before);
        entries(end + 1, 1) = entry;
        reportProgress(settings.progress_fn, entry, corrected(end));
        if ~accepted
            reason = correction_reason;
            if strcmp(settings.step_control, 'fixed')
                break
            end
            next_step = step / 2;
            if next_step < settings.min_step
                reason = ['minimum step reached after: ', correction_reason];
                break
            end
            continue
        end
        unknowns = corrected(1:count);
        epsilon = corrected(end);
        tangent = new_tangent;
        point = struct('unknowns', unknowns, 'epsilon', epsilon, 'tangent', tangent, ...
                       'step', step, 'iterations', iterations, 'turn_angle', turn);
        path(end + 1, 1) = point;
        if landing
            converged = true;
            reason = 'target reached';
        elseif strcmp(settings.step_control, 'adaptive')
            next_step = min(settings.max_step, step / step_factor);
            if next_step < settings.min_step
                reason = 'minimum step reached after adaptive step control';
                break
            end
        end
    end
    log = struct2table(entries);
    info = struct('converged', converged, 'reason', reason);
    if ~converged && nargout < 3
        warning('coa:shooting:pseudoArclength:NotConverged', '%s.', reason);
    end

    function varargout = Counted_Residual(varargin)
        residual_evaluations = residual_evaluations + 1;
        [varargout{1:nargout}] = original_residual_fn(varargin{:});
    end

end

function settings = parseOptions(options, count)
    settings = struct('metric_mask', true(count, 1), 'initial_step', 0.02, ...
                      'max_corrector_iterations', 6, 'max_steps', 1000, ...
                      'target', 1, 'residual_tolerance', 1e-11, ...
                      'step_tolerance', 1e-10, 'progress_fn', [], ...
                      'step_control', 'adaptive', 'target_iterations', 3, ...
                      'nominal_angle', 0.1, 'max_contraction', 0.5, ...
                      'min_step', 1e-5, 'max_step', 0.2);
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
    positive = {'initial_step', 'residual_tolerance', 'step_tolerance', ...
                'nominal_angle', 'max_contraction', 'min_step', 'max_step'};
    for k = 1:numel(positive)
        validateattributes(settings.(positive{k}), {'double'}, ...
                           {'real', 'finite', 'scalar', 'positive'}, ...
                           mfilename, ['options.', positive{k}]);
    end
    integers = {'max_corrector_iterations', 'max_steps', 'target_iterations'};
    for k = 1:numel(integers)
        validateattributes(settings.(integers{k}), {'double'}, ...
                           {'real', 'finite', 'scalar', 'integer', 'positive'}, ...
                           mfilename, ['options.', integers{k}]);
    end
    validateattributes(settings.target, {'double'}, {'real', 'finite', 'scalar'}, ...
                       mfilename, 'options.target');
    settings.step_control = validatestring(settings.step_control, ...
                                           {'adaptive', 'fixed'}, mfilename, ...
                                           'options.step_control');
    if settings.min_step > settings.max_step || ...
            (strcmp(settings.step_control, 'adaptive') && ...
             (settings.initial_step < settings.min_step || ...
              settings.initial_step > settings.max_step))
        error('coa:shooting:pseudoArclength:InvalidOptions', ...
              'Adaptive steps must satisfy min_step <= initial_step <= max_step.');
    end
    if ~isempty(settings.progress_fn)
        validateattributes(settings.progress_fn, {'function_handle'}, {'scalar'}, ...
                           mfilename, 'options.progress_fn');
    end
end

function entry = makeEntry(attempt, step, epsilon, iterations, residual_norm, ...
                           accepted, landing, reason, stats, turn, factor, evaluations)
    entry = struct('attempt', attempt, 'step', step, 'epsilon', epsilon, ...
                   'iterations', iterations, 'residual_norm', residual_norm, ...
                   'accepted', accepted, 'landing', landing, 'reason', reason, ...
                   'corrector_iterations', stats.iterations, 'omega', stats.omega, ...
                   'contraction', stats.contraction, 'turn_angle', turn, ...
                   'factor', factor, 'diagnostic', stats.diagnostic, ...
                   'residual_evaluations', evaluations);
end

function combined = joinDiagnostic(first, second)
    if strlength(first) == 0
        combined = second;
    elseif strlength(second) == 0
        combined = first;
    else
        combined = first + "; " + second;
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

function [corrected, tangent, iteration, residual_norm, reason, stats] = ...
        correctPoint(residual_fn, previous, old_tangent, metric, step, ...
                     predicted, settings)
    corrected = predicted;
    tangent = [];
    reason = 'maximum corrector iterations reached';
    count = numel(previous) - 1;
    stats = struct('iterations', 0, 'omega', NaN, 'contraction', NaN, ...
                   'diagnostic', "");
    first_norm = NaN;
    last_corrected = corrected;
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
            if strcmp(settings.step_control, 'adaptive') && ...
                    ~validTangent(tangent, metric)
                reason = 'zero or nonfinite tangent metric';
                return
            end
            tangent = normalizeTangent(tangent, metric);
            if strcmp(settings.step_control, 'adaptive') && iteration >= 2
                numerator = metricNorm(corrected - last_corrected, metric);
                denominator = metricNorm(corrected - predicted, metric);
                if ~isfinite(numerator) || ~isfinite(denominator)
                    reason = 'nonfinite progress metric';
                    return
                elseif denominator == 0
                    stats.diagnostic = joinDiagnostic(stats.diagnostic, ...
                                                      "progress ratio unavailable");
                else
                    stats.omega = numerator / denominator;
                    if ~isfinite(stats.omega)
                        reason = 'nonfinite progress ratio';
                        return
                    end
                end
            end
            stats.iterations = iteration;
            reason = '';
            return
        end
        if iteration == settings.max_corrector_iterations
            stats.iterations = iteration;
            return
        end
        if strcmp(settings.step_control, 'adaptive') && iteration < 2
            delta_norm = metricNorm(delta, metric);
            if ~isfinite(delta_norm)
                reason = 'nonfinite correction metric';
                return
            elseif iteration == 0
                first_norm = delta_norm;
            elseif first_norm == 0
                stats.diagnostic = joinDiagnostic(stats.diagnostic, ...
                                                  "contraction ratio unavailable");
            else
                stats.contraction = delta_norm / first_norm;
                if ~isfinite(stats.contraction)
                    reason = 'nonfinite contraction ratio';
                    return
                end
            end
        end
        last_corrected = corrected;
        corrected = corrected + delta;
        stats.iterations = iteration + 1;
        if any(~isfinite(corrected))
            reason = 'nonfinite corrected point';
            return
        end
        if strcmp(settings.step_control, 'adaptive') && iteration == 1 && ...
                stats.contraction > settings.max_contraction
            reason = 'contraction threshold exceeded';
            iteration = stats.iterations;
            return
        end
    end
end

function magnitude = metricNorm(value, metric)
    magnitude = norm(value(logical(metric)));
end

function [tangent, reason] = tangentAt(jacobian, partial, previous, metric, settings)
    bordered = [jacobian, sparse(partial); sparse((metric .* previous).')];
    tangent = [];
    reason = '';
    if illConditioned(bordered)
        reason = 'singular or ill-conditioned landing tangent';
        return
    end
    tangent = bordered \ [zeros(numel(previous) - 1, 1); 1];
    if strcmp(settings.step_control, 'adaptive') && ~validTangent(tangent, metric)
        reason = 'zero or nonfinite landing tangent metric';
        return
    end
    tangent = normalizeTangent(tangent, metric);
end

function valid = validTangent(tangent, metric)
    squared_norm = tangent.' * (metric .* tangent);
    valid = all(isfinite(tangent)) && isfinite(squared_norm) && squared_norm > 0;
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
