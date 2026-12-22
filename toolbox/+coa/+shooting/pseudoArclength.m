% Copyright (c) 2026 Andrew Binder

function [points, attempts, info] = pseudoArclength(residual_fn, unknowns, epsilon, ...
                                                    options)
    % PSEUDOARCLENGTH Continue a residual through folds.
    %   [points, attempts, info] = coa.shooting.pseudoArclength(residual_fn,
    %   unknowns, epsilon, Name=Value) uses residual_fn(z, epsilon) returning
    %   [residual, d_unknowns, d_epsilon]. The initial point must be a root.
    %   Name-value options (defaults in the arguments block):
    %     metric_mask      unknowns in the arclength metric; not multipliers
    %     step_control     'adaptive', or 'fixed' at initial_step until landing
    %     target           final epsilon
    %     start_direction  'target', or 'increasing' (target behind a fold)
    %     landing_tolerance  residual tolerance at the target, if tighter
    %     max_corrector_iterations, max_steps, residual_tolerance,
    %     step_tolerance, and the adaptive settings min_step, max_step,
    %     target_iterations, nominal_angle and max_contraction
    %   Adaptive failures (a point that cannot be propagated is one) halve the
    %   step; fixed-mode failures stop. progress_fn, if supplied, gets a struct
    %   with attempt, epsilon, step, iterations, accepted, landing, reason and
    %   unknowns (corrected; [] if rejected). points holds the accepted points,
    %   attempts is a table of all, and info has converged and reason.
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
        options.start_direction {mustBeMember(options.start_direction, ...
                                              {'target', 'increasing'})} = 'target'
        options.landing_tolerance (1, 1) double {mustBePositive} = Inf
        options.max_corrector_iterations (1, 1) double ...
            {mustBeInteger, mustBePositive} = 6
        options.max_steps (1, 1) double {mustBeInteger, mustBePositive} = 1000
        options.residual_tolerance (1, 1) double {mustBeFinite, mustBePositive} = ...
            coa.shooting.internal.defaultTolerance("residual")
        options.step_tolerance (1, 1) double {mustBeFinite, mustBePositive} = ...
            coa.shooting.internal.defaultTolerance("step")
        options.min_step (1, 1) double {mustBeFinite, mustBePositive} = 1e-5
        options.max_step (1, 1) double {mustBeFinite, mustBePositive} = 0.2
        options.target_iterations (1, 1) double {mustBeInteger, mustBePositive} = 3
        options.nominal_angle (1, 1) double {mustBeFinite, mustBePositive} = 0.1
        options.max_contraction (1, 1) double {mustBeFinite, mustBePositive} = 0.5
        options.progress_fn {mustBeEmptyOrHandle} = []
    end

    settings = options;
    checkSettings(settings, numel(unknowns));
    metric = [double(settings.metric_mask); 1];

    % Every residual call goes through Counted_Residual so attempts can report
    % evaluations per attempt; checked also checks sizes and finiteness.
    residual_evaluations = 0;
    original_residual_fn = residual_fn;
    evaluator = struct('raw', @Counted_Residual, 'count', @Evaluation_Count);
    evaluator.checked = @(z, epsilon) ...
        coa.shooting.internal.checkedResidual(@Counted_Residual, z, epsilon);

    tangent = initialTangent(evaluator, unknowns, epsilon, metric, settings);
    start = struct('unknowns', unknowns, 'epsilon', epsilon, 'tangent', tangent, ...
                   'step', 0, 'iterations', 0, 'turn_angle', 0);
    [points, entries, info] = continuation(start, evaluator, metric, settings);
    attempts = struct2table(entries);
    if ~info.converged && nargout < 3
        warning('coa:shooting:pseudoArclength:NotConverged', '%s.', info.reason);
    end

    function varargout = Counted_Residual(varargin)
        residual_evaluations = residual_evaluations + 1;
        [varargout{1:nargout}] = original_residual_fn(varargin{:});
    end

    function count = Evaluation_Count()
        count = residual_evaluations;
    end

end

function tangent = initialTangent(evaluator, unknowns, epsilon, metric, settings)
    % INITIALTANGENT Unit tangent at the initial root (eq:hh-tangent).
    %   Solves J dz = -d_epsilon with d_epsilon = 1, then turns to a target
    %   below epsilon unless start_direction is 'increasing'. Errors if the
    %   point is not a root or J is ill-conditioned.
    [residual, jacobian, partial] = evaluator.checked(unknowns, epsilon);
    if norm(residual, Inf) >= settings.residual_tolerance
        error('coa:shooting:pseudoArclength:BadInitialPoint', ...
              'The initial residual must be below the residual tolerance.');
    end
    if coa.shooting.internal.illConditioned(jacobian)
        error('coa:shooting:pseudoArclength:BadInitialTangent', ...
              'The initial unknown Jacobian is singular or ill-conditioned.');
    end
    tangent = [-(jacobian \ partial); 1];
    if strcmp(settings.start_direction, 'target') && settings.target < epsilon
        tangent = -tangent;
    end
    tangent = coa.shooting.internal.normalizeTangent(tangent, metric);
end

function [points, entries, info] = continuation(start, evaluator, metric, settings)
    % CONTINUATION Predict, correct and judge steps from start to the target.
    %   points is the column of accepted points (start first), entries one log
    %   row per attempt (makeEntry), and info has converged and reason.
    %   Adaptive failures halve the step; fixed-mode failures stop.
    points = start;
    point = start;
    blank = struct('step', 0, 'predicted', 0, 'landing', false);
    entries = repmat(makeEntry(0, blank, blankOutcome(), 0), 0, 1);
    out_of_steps = 'maximum steps reached';
    info = struct('converged', start.epsilon == settings.target, ...
                  'reason', out_of_steps);
    if info.converged
        info.reason = 'target reached';
    end
    next_step = settings.initial_step;
    correct = @coa.shooting.internal.correctBordered;
    for attempt = 1:settings.max_steps
        if info.converged
            break
        end
        previous = [point.unknowns; point.epsilon];
        evaluations_before = evaluator.count();
        prediction = coa.shooting.internal.predictStep(previous, point.tangent, ...
                                                       next_step, settings.target);
        outcome = correct(evaluator.checked, prediction, metric, settings);
        if isempty(outcome.reason) && ~prediction.landing && ...
                (point.epsilon - settings.target) * ...
                (outcome.corrected(end) - settings.target) <= 0
            % Curvature can move the corrected point across an un-crossed
            % predictor. Log this attempt, then retry with the step scaled so
            % the linear estimate of epsilon lands on the target.
            entries = logAttempt(entries, prediction, refinementOutcome(outcome), ...
                                 evaluator.count() - evaluations_before, settings);
            evaluations_before = evaluator.count();
            prediction = rescaleToTarget(prediction, outcome.corrected(end), ...
                                         settings.target);
            outcome = correct(evaluator.checked, prediction, metric, settings);
        end

        corrector_iterations = outcome.iterations;
        if isempty(outcome.reason) && prediction.landing
            outcome = coa.shooting.internal.polishLanding(outcome, point.tangent, ...
                                                          evaluator, metric, settings);
        end
        outcome = coa.shooting.internal.judgeStep(outcome, point.tangent, ...
                                                  corrector_iterations, metric, ...
                                                  settings);
        entries = logAttempt(entries, prediction, outcome, ...
                             evaluator.count() - evaluations_before, settings);
        if ~outcome.accepted
            [next_step, info.reason, stop] = afterRejection(prediction.step, ...
                                                            outcome.reason, settings);
            if stop
                break
            end
            continue
        end

        point = struct('unknowns', outcome.corrected(1:end - 1), ...
                       'epsilon', outcome.corrected(end), ...
                       'tangent', outcome.tangent, 'step', prediction.step, ...
                       'iterations', outcome.iterations, 'turn_angle', outcome.turn);
        points(end + 1, 1) = point; %#ok<AGROW>
        info.reason = out_of_steps;  % no longer an earlier rejection's

        % Fixed mode keeps next_step; adaptive mode divides by the step factor.
        if prediction.landing
            info.converged = true;
            info.reason = 'target reached';
        elseif strcmp(settings.step_control, 'adaptive')
            next_step = min(settings.max_step, prediction.step / outcome.factor);
            if next_step < settings.min_step
                info.reason = 'minimum step reached after adaptive step control';
                break
            end
        end
    end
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

function [next_step, reason, stop] = afterRejection(step, failure, settings)
    % AFTERREJECTION Halve the step after a rejected attempt (adaptive mode).
    %   Fixed mode stops at once; adaptive mode stops below min_step. reason
    %   is the stopping reason should the walk stop now.
    reason = failure;
    next_step = step / 2;
    stop = strcmp(settings.step_control, 'fixed');
    if ~stop && next_step < settings.min_step
        reason = ['minimum step reached after: ', failure];
        stop = true;
    end
end

function outcome = refinementOutcome(outcome)
    % REFINEMENTOUTCOME Mark a corrector result as the unaccepted pre-refinement try.
    outcome.reason = "target crossing refinement";
    outcome.accepted = false;
    outcome.turn = NaN;
    outcome.factor = NaN;
end

function prediction = rescaleToTarget(prediction, corrected_epsilon, target)
    % RESCALETOTARGET Scale the step so epsilon's linear estimate lands on target.
    %   corrected_epsilon is where the corrector ended from this prediction;
    %   the rescaled prediction is marked as landing.
    epsilon = prediction.previous(end);
    fraction = (target - epsilon) / (corrected_epsilon - epsilon);
    prediction.step = prediction.step * fraction;
    prediction.predicted = prediction.previous + ...
                           prediction.step * prediction.old_tangent;
    prediction.landing = true;
end

function entries = logAttempt(entries, prediction, outcome, evaluations, settings)
    % LOGATTEMPT Append an attempt's log row and report it to progress_fn.
    entry = makeEntry(numel(entries) + 1, prediction, outcome, evaluations);
    entries(end + 1, 1) = entry;
    reportProgress(settings.progress_fn, entry, outcome.corrected);
end

function outcome = blankOutcome()
    % BLANKOUTCOME An outcome with every field makeEntry reads, for the empty log.
    stats = struct('iterations', 0, 'omega', NaN, 'contraction', NaN, ...
                   'diagnostic', "");
    outcome = struct('iterations', 0, 'residual_norm', 0, 'accepted', false, ...
                     'reason', "", 'stats', stats, 'turn', NaN, 'factor', NaN);
end

function entry = makeEntry(attempt, prediction, outcome, evaluations)
    % MAKEENTRY One log row; epsilon is the predicted epsilon of the attempt.
    %   prediction is from predictStep and outcome from judgeStep (or a
    %   correctBordered result with accepted, turn and factor added).
    stats = outcome.stats;
    entry = struct('attempt', attempt, 'step', prediction.step, ...
                   'epsilon', prediction.predicted(end), ...
                   'iterations', outcome.iterations, ...
                   'residual_norm', outcome.residual_norm, ...
                   'accepted', outcome.accepted, 'landing', prediction.landing, ...
                   'reason', string(outcome.reason), ...
                   'corrector_iterations', stats.iterations, 'omega', stats.omega, ...
                   'contraction', stats.contraction, 'turn_angle', outcome.turn, ...
                   'factor', outcome.factor, 'diagnostic', stats.diagnostic, ...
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
