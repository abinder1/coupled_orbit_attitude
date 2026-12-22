% Copyright (c) 2026 Andrew Binder

function result = correctBordered(evaluate_fn, prediction, metric, settings)
    % CORRECTBORDERED Correct a pseudo-arclength predictor with bordered Newton steps.
    %   result = coa.shooting.internal.correctBordered(evaluate_fn, prediction,
    %   metric, settings) solves the residual and arclength conditions from
    %   prediction.predicted, a [z; epsilon] column (coa.shooting.internal.
    %   predictStep). evaluate_fn returns the checked [residual, sparse
    %   d_unknowns, d_epsilon], metric is the 0/1 arclength weight and settings
    %   the coa.shooting.pseudoArclength options. result has corrected (last),
    %   tangent, iterations, residual_norm, reason ('' if converged) and stats.
    %   Implements eq:hh-arclength and eq:hh-step-control
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        evaluate_fn (1, 1) function_handle
        prediction (1, 1) struct
        metric (:, 1) double
        settings (1, 1) struct
    end

    adaptive = strcmp(settings.step_control, 'adaptive');
    result = startingResult(prediction.predicted);
    first_norm = NaN;
    last_corrected = result.corrected;

    for iteration = 0:settings.max_corrector_iterations
        result.iterations = iteration;
        [augmented, bordered, failure] = ...
            borderedSystem(evaluate_fn, result.corrected, prediction, metric);
        if ~isempty(failure)
            result.reason = failure;
            return
        end
        result.residual_norm = norm(augmented, Inf);
        if coa.shooting.internal.illConditioned(bordered)
            result.reason = 'singular or ill-conditioned bordered Jacobian';
            return
        end

        factor = decomposition(bordered, 'lu');
        delta = -(factor \ augmented);
        if any(~isfinite(delta))
            result.reason = 'nonfinite bordered correction';
            return
        end
        if result.residual_norm < settings.residual_tolerance && ...
                norm(delta, Inf) < settings.step_tolerance
            result = convergedResult(result, factor, last_corrected, prediction, ...
                                     metric, adaptive);
            return
        end
        if iteration == settings.max_corrector_iterations
            result.stats.iterations = iteration;
            return
        end

        % First contraction ratio |delta_1| / |delta_0|, compared with
        % max_contraction after the second step.
        if adaptive && iteration < 2
            [result.stats, first_norm, failure] = ...
                contractionRatio(result.stats, first_norm, delta, metric);
            if ~isempty(failure)
                result.reason = failure;
                return
            end
        end

        last_corrected = result.corrected;
        result.corrected = result.corrected + delta;
        result.stats.iterations = iteration + 1;
        if any(~isfinite(result.corrected))
            result.reason = 'nonfinite corrected point';
            return
        end
        if adaptive && iteration == 1 && ...
                result.stats.contraction > settings.max_contraction
            result.reason = 'contraction threshold exceeded';
            result.iterations = result.stats.iterations;
            return
        end
    end
end

function result = startingResult(predicted)
    % STARTINGRESULT The result before the first iteration, at the predictor.
    %   reason holds the failure that stands if the iterations run out; stats
    %   has the iterations, the progress ratio omega, the first contraction
    %   ratio and a diagnostic string.
    result = struct('corrected', predicted, 'tangent', [], ...
                    'iterations', 0, 'residual_norm', NaN, ...
                    'reason', 'maximum corrector iterations reached', ...
                    'stats', struct('iterations', 0, 'omega', NaN, ...
                                    'contraction', NaN, 'diagnostic', ""));
end

function result = convergedResult(result, factor, last_corrected, prediction, ...
                                  metric, adaptive)
    % CONVERGEDRESULT New unit tangent and progress ratio at a converged iterate.
    %   factor is the bordered system's LU decomposition; the new tangent
    %   reuses it, solving [J, d_epsilon; t_old' M] t = [0; 1]. reason
    %   becomes '' unless the tangent or the progress ratio is unusable.
    iteration = result.iterations;
    count = numel(result.corrected) - 1;
    [result.tangent, valid] = ...
        coa.shooting.internal.normalizeTangent(factor \ [zeros(count, 1); 1], ...
                                               metric, adaptive);
    if ~valid
        result.reason = 'zero or nonfinite tangent metric';
        return
    end
    if adaptive && iteration >= 2
        [result.stats, failure] = ...
            progressRatio(result.stats, result.corrected - last_corrected, ...
                          result.corrected - prediction.predicted, metric);
        if ~isempty(failure)
            result.reason = failure;
            return
        end
    end
    result.stats.iterations = iteration;
    result.reason = '';
end

function [augmented, bordered, reason] = borderedSystem(evaluate_fn, corrected, ...
                                                        prediction, metric)
    % BORDEREDSYSTEM Residual plus arclength row, and its bordered Jacobian.
    %   H(z, epsilon) = 0 is bordered by the old tangent's arclength row
    %   t' M (y - y_prev) = step (eq:hh-arclength); corrected is [z; epsilon].
    %   reason is '' unless the point cannot be propagated (trialFailureReason).
    augmented = [];
    bordered = [];
    reason = '';
    try
        [residual, jacobian, partial] = evaluate_fn(corrected(1:end - 1), ...
                                                    corrected(end));
    catch problem
        reason = trialFailureReason(problem);
        return
    end
    border = (metric .* prediction.old_tangent).';
    arclength = border * (corrected - prediction.previous) - prediction.step;
    augmented = [residual; arclength];
    bordered = [jacobian, sparse(partial); sparse(border)];
end

function [stats, reason] = progressRatio(stats, last_change, total_change, metric)
    % PROGRESSRATIO Progress ratio omega = |y_k - y_(k-1)| / |y_k - y_0|.
    %   A contraction estimate for the step control (needs two steps).
    %   reason is '' unless a metric or the ratio is nonfinite; a zero
    %   denominator leaves omega NaN and adds a diagnostic.
    import coa.shooting.internal.joinDiagnostic
    reason = '';
    numerator = metricNorm(last_change, metric);
    denominator = metricNorm(total_change, metric);
    if ~isfinite(numerator) || ~isfinite(denominator)
        reason = 'nonfinite progress metric';
    elseif denominator == 0
        stats.diagnostic = joinDiagnostic(stats.diagnostic, ...
                                          "progress ratio unavailable");
    else
        stats.omega = numerator / denominator;
        if ~isfinite(stats.omega)
            reason = 'nonfinite progress ratio';
        end
    end
end

function [stats, first_norm, reason] = contractionRatio(stats, first_norm, ...
                                                        delta, metric)
    % CONTRACTIONRATIO Record |delta_0|, then the ratio |delta_1| / |delta_0|.
    %   first_norm is NaN before the first correction. reason is '' unless a
    %   norm or the ratio is nonfinite; a zero first norm leaves the ratio
    %   NaN and adds a diagnostic.
    import coa.shooting.internal.joinDiagnostic
    reason = '';
    delta_norm = metricNorm(delta, metric);
    if ~isfinite(delta_norm)
        reason = 'nonfinite correction metric';
    elseif isnan(first_norm)
        first_norm = delta_norm;
    elseif first_norm == 0
        stats.diagnostic = joinDiagnostic(stats.diagnostic, ...
                                          "contraction ratio unavailable");
    else
        stats.contraction = delta_norm / first_norm;
        if ~isfinite(stats.contraction)
            reason = 'nonfinite contraction ratio';
        end
    end
end

function magnitude = metricNorm(value, metric)
    % METRICNORM 2-norm over the components the 0/1 metric selects.
    magnitude = norm(value(logical(metric)));
end
