% Copyright (c) 2026 Andrew Binder

function [corrected, tangent, iteration, residual_norm, reason, stats] = ...
        correctBordered(evaluate_fn, previous, old_tangent, metric, step, ...
                        predicted, settings)
    % CORRECTBORDERED Correct a pseudo-arclength predictor with bordered Newton steps.
    %   [corrected, tangent, iteration, residual_norm, reason, stats] =
    %   coa.shooting.internal.correctBordered(evaluate_fn, previous,
    %   old_tangent, metric, step, predicted, settings) solves the residual
    %   and the arclength condition from the predicted [z; epsilon]. evaluate_fn
    %   returns the checked [residual, sparse d_unknowns, d_epsilon]; previous
    %   and old_tangent are the last accepted point and its unit tangent, and
    %   metric is the 0/1 arclength weight. settings holds the
    %   coa.shooting.pseudoArclength options. reason is '' on convergence,
    %   when tangent is the new unit tangent. stats records the corrector
    %   iterations, the progress ratio omega, the first contraction ratio and
    %   a diagnostic string.
    %   Implements eq:hh-arclength and eq:hh-step-control
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    adaptive = strcmp(settings.step_control, 'adaptive');
    corrected = predicted;
    tangent = [];
    reason = 'maximum corrector iterations reached';
    count = numel(previous) - 1;
    stats = struct('iterations', 0, 'omega', NaN, 'contraction', NaN, ...
                   'diagnostic', "");
    first_norm = NaN;
    last_corrected = corrected;

    for iteration = 0:settings.max_corrector_iterations
        [residual, jacobian, partial] = evaluate_fn(corrected(1:count), corrected(end));
        % Augmented system: H(z, epsilon) = 0 plus the arclength row
        % t' M (y - y_prev) = step, bordered by the old tangent (eq:hh-arclength).
        arclength = (metric .* old_tangent).' * (corrected - previous) - step;
        augmented = [residual; arclength];
        residual_norm = norm(augmented, Inf);
        bordered = [jacobian, sparse(partial); sparse((metric .* old_tangent).')];
        if coa.shooting.internal.illConditioned(bordered)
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
            % Converged: the new tangent reuses the factorization, solving
            % [J, d_epsilon; t_old' M] t = [0; 1].
            tangent = factor \ [zeros(count, 1); 1];
            [tangent, valid] = ...
                coa.shooting.internal.normalizeTangent(tangent, metric, adaptive);
            if ~valid
                reason = 'zero or nonfinite tangent metric';
                return
            end

            % Progress ratio omega = |y_k - y_(k-1)| / |y_k - y_0|, a
            % contraction estimate for the step control (needs two steps).
            if adaptive && iteration >= 2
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

        % First contraction ratio |delta_1| / |delta_0|, compared with
        % max_contraction after the second step.
        if adaptive && iteration < 2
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
        if adaptive && iteration == 1 && ...
                stats.contraction > settings.max_contraction
            reason = 'contraction threshold exceeded';
            iteration = stats.iterations;
            return
        end
    end
end

function magnitude = metricNorm(value, metric)
    % 2-norm over the components the 0/1 metric selects.
    magnitude = norm(value(logical(metric)));
end

function combined = joinDiagnostic(first, second)
    % Join two diagnostic strings with "; ", skipping empty ones.
    if strlength(first) == 0
        combined = second;
    elseif strlength(second) == 0
        combined = first;
    else
        combined = first + "; " + second;
    end
end
