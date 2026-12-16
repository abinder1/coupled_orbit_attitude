% Copyright (c) 2026 Andrew Binder

function [path, log, info] = pseudoArclength(residual_fn, unknowns, epsilon, options)
    % PSEUDOARCLENGTH Continue a residual through folds.
    %   [path, log, info] = coa.shooting.pseudoArclength(residual_fn,
    %   unknowns, epsilon, Name=Value) uses residual_fn(z, epsilon) returning
    %   [residual, d_unknowns, d_epsilon]. The initial point must be a root.
    %   Name-value options:
    %     metric_mask      unknowns in the arclength metric (default all);
    %                      exclude multipliers
    %     step_control     'adaptive' (default) or 'fixed', which keeps
    %                      initial_step (default 0.02) except at landing
    %     target           final epsilon (default 1)
    %     max_corrector_iterations, max_steps   6 and 1000
    %     residual_tolerance, step_tolerance    1e-11 and 1e-10
    %     min_step, max_step, target_iterations, nominal_angle,
    %     max_contraction  adaptive settings: 1e-5, 0.2, 3, 0.1 and 0.5
    %   Adaptive failures halve the step; fixed-mode failures stop.
    %   progress_fn, if supplied, receives a struct after each attempt
    %   with attempt, epsilon, step, iterations, accepted, landing, reason
    %   and unknowns (the corrected vector for accepted attempts, [] otherwise).
    %   path holds accepted points, log records every attempt, and info
    %   reports convergence or the reason for stopping.
    %   Implements eq:hh-tangent, eq:hh-arclength and eq:hh-step-control
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        residual_fn (1, 1) function_handle
        unknowns (:, 1) double {mustBeReal, mustBeFinite, mustBeNonempty}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        options.metric_mask (:, 1) logical = true(numel(unknowns), 1)
        options.step_control (1, :) char ...
            {mustBeMember(options.step_control, {'adaptive', 'fixed'})} = 'adaptive'
        options.initial_step (1, 1) double {mustBeFinite, mustBePositive} = 0.02
        options.target (1, 1) double {mustBeReal, mustBeFinite} = 1
        options.max_corrector_iterations (1, 1) double ...
            {mustBeInteger, mustBePositive} = 6
        options.max_steps (1, 1) double {mustBeInteger, mustBePositive} = 1000
        options.residual_tolerance (1, 1) double ...
            {mustBeFinite, mustBePositive} = 1e-11
        options.step_tolerance (1, 1) double {mustBeFinite, mustBePositive} = 1e-10
        options.min_step (1, 1) double {mustBeFinite, mustBePositive} = 1e-5
        options.max_step (1, 1) double {mustBeFinite, mustBePositive} = 0.2
        options.target_iterations (1, 1) double {mustBeInteger, mustBePositive} = 3
        options.nominal_angle (1, 1) double {mustBeFinite, mustBePositive} = 0.1
        options.max_contraction (1, 1) double {mustBeFinite, mustBePositive} = 0.5
        options.progress_fn {mustBeEmptyOrHandle} = []
    end

    settings = options;
    checkSettings(settings, numel(unknowns));

    % Every residual call goes through Counted_Residual so the log can report
    % evaluations per attempt; evaluate_fn also checks sizes and finiteness.
    residual_evaluations = 0;
    original_residual_fn = residual_fn;
    residual_fn = @Counted_Residual;
    evaluate_fn = @(z, epsilon) evaluate(residual_fn, z, epsilon);
    metric = [double(settings.metric_mask); 1];
    count = numel(unknowns);

    % The initial tangent solves J dz = -d_epsilon with d_epsilon = 1
    % (eq:hh-tangent), so it points toward increasing epsilon.
    [residual, jacobian, partial] = evaluate(residual_fn, unknowns, epsilon);
    if norm(residual, Inf) >= settings.residual_tolerance
        error('coa:shooting:pseudoArclength:BadInitialPoint', ...
              'The initial residual must be below the residual tolerance.');
    end
    if coa.shooting.internal.illConditioned(jacobian)
        error('coa:shooting:pseudoArclength:BadInitialTangent', ...
              'The initial unknown Jacobian is singular or ill-conditioned.');
    end
    tangent = [-(jacobian \ partial); 1];
    tangent = coa.shooting.internal.normalizeTangent(tangent, metric);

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

    correct = @coa.shooting.internal.correctBordered;
    for attempt = 1:settings.max_steps
        if converged
            break
        end
        % Predict along the tangent. If the predictor reaches or passes the
        % target, shorten the step so its epsilon lands exactly on it.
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

        prediction = struct('previous', previous, 'old_tangent', tangent, ...
                            'step', step, 'predicted', predicted);
        [corrected, new_tangent, iterations, residual_norm, ...
         correction_reason, stats] = unpack(correct(evaluate_fn, prediction, ...
                                                    metric, settings));
        if isempty(correction_reason) && ~landing && ...
                (epsilon - settings.target) * (corrected(end) - settings.target) <= 0
            % Curvature can move the corrected point across an un-crossed predictor.
            % Log this attempt, then retry with the step scaled so the linear
            % estimate of epsilon lands on the target.
            entry = makeEntry(numel(entries) + 1, step, predicted(end), iterations, ...
                              residual_norm, false, false, ...
                              "target crossing refinement", stats, NaN, NaN, ...
                              residual_evaluations - evaluations_before);
            entries(end + 1, 1) = entry;
            reportProgress(settings.progress_fn, entry, corrected);
            evaluations_before = residual_evaluations;
            fraction = (settings.target - epsilon) / (corrected(end) - epsilon);
            step = step * fraction;
            predicted = previous + step * tangent;
            prediction.step = step;
            prediction.predicted = predicted;
            [corrected, new_tangent, iterations, residual_norm, ...
             correction_reason, stats] = unpack(correct(evaluate_fn, prediction, ...
                                                        metric, settings));
            landing = true;
        end

        % A landing point is polished at fixed epsilon = target, and its
        % tangent recomputed there.
        corrector_iterations = iterations;
        if isempty(correction_reason) && landing
            newton = @coa.shooting.newtonCorrect;
            [landed, landing_info] = ...
                newton(residual_fn, corrected(1:count), settings.target, ...
                       'residual_tolerance', settings.residual_tolerance, ...
                       'step_tolerance', settings.step_tolerance);
            iterations = iterations + landing_info.iterations;
            residual_norm = landing_info.final_residual;
            if landing_info.converged
                corrected = [landed; settings.target];
                [~, final_jacobian, final_partial] = ...
                    evaluate(residual_fn, landed, settings.target);
                [new_tangent, correction_reason] = ...
                    coa.shooting.internal.landingTangent(final_jacobian, ...
                                                         final_partial, tangent, ...
                                                         metric, settings);
            else
                correction_reason = ['landing: ', landing_info.reason];
            end
        end

        % Accept unless the corrector failed, the turn angle is undefined or
        % the adaptive angle guard rejects the step.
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
                [step_factor, diagnostic, reject] = ...
                    step_control(corrector_iterations, stats.omega, turn, settings);
                notes = [stats.diagnostic, diagnostic];
                stats.diagnostic = strjoin(notes(strlength(notes) > 0), "; ");
                if reject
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
        reportProgress(settings.progress_fn, entry, corrected);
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

        % Fixed mode keeps next_step; adaptive mode divides by the step factor.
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

function [corrected, tangent, iterations, residual_norm, reason, stats] = ...
        unpack(result)
    % Split a correctBordered result into the loop's variables.
    corrected = result.corrected;
    tangent = result.tangent;
    iterations = result.iterations;
    residual_norm = result.residual_norm;
    reason = result.reason;
    stats = result.stats;
end

function checkSettings(settings, count)
    % Cross-option checks the arguments block cannot express.
    validateattributes(settings.metric_mask, {'logical'}, {'size', [count, 1]}, ...
                       mfilename, 'metric_mask');
    if settings.min_step > settings.max_step || ...
            (strcmp(settings.step_control, 'adaptive') && ...
             (settings.initial_step < settings.min_step || ...
              settings.initial_step > settings.max_step))
        error('coa:shooting:pseudoArclength:InvalidOptions', ...
              'Adaptive steps must satisfy min_step <= initial_step <= max_step.');
    end
end

function mustBeEmptyOrHandle(value)
    % progress_fn validator: [] or a scalar function handle.
    if ~isempty(value)
        validateattributes(value, {'function_handle'}, {'scalar'}, ...
                           mfilename, 'progress_fn');
    end
end

function entry = makeEntry(attempt, step, epsilon, iterations, residual_norm, ...
                           accepted, landing, reason, stats, turn, factor, evaluations)
    % One log row; epsilon is the predicted epsilon of the attempt.
    entry = struct('attempt', attempt, 'step', step, 'epsilon', epsilon, ...
                   'iterations', iterations, 'residual_norm', residual_norm, ...
                   'accepted', accepted, 'landing', landing, 'reason', reason, ...
                   'corrector_iterations', stats.iterations, 'omega', stats.omega, ...
                   'contraction', stats.contraction, 'turn_angle', turn, ...
                   'factor', factor, 'diagnostic', stats.diagnostic, ...
                   'residual_evaluations', evaluations);
end

function reportProgress(progress_fn, entry, corrected)
    % The callback sees the corrected epsilon rather than the predicted one.
    if ~isempty(progress_fn)
        entry.epsilon = corrected(end);
        entry.unknowns = [];
        if entry.accepted
            entry.unknowns = corrected(1:end - 1);
        end
        progress_fn(entry);
    end
end

function [residual, jacobian, partial] = evaluate(residual_fn, unknowns, epsilon)
    % Call residual_fn, check sizes and finiteness, and return a sparse Jacobian.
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
