% Copyright (c) 2026 Andrew Binder

function result = continueHomotopy(patches, parameters, options)
    % CONTINUEHOMOTOPY Continue a multiple-shooting reference to epsilon = 1.
    %   result = coa.shooting.continueHomotopy(patches, parameters, Name=Value)
    %   constructs the weighted KKT problem, checks the reference at epsilon
    %   zero, and runs pseudo-arclength continuation. It returns patches,
    %   multipliers, path, log, converged, reason, start_correction and options.
    %   The cost weights are coa.shooting.leastChangeWeights.
    %   Name-value options (defaults in the arguments block):
    %   residual_tolerance and step_tolerance, used by both correctors;
    %   continuation, a struct of coa.shooting.pseudoArclength name-value
    %   options other than metric_mask, target and the tolerances (default
    %   adaptive steps); segment, a struct of coa.shooting.propagateSegment
    %   name-value options; fixed_epoch_index optionally fixes one free patch
    %   epoch to its reference value by adding a constraint and multiplier.
    %   Output options hold these settings, the sparse weights and the
    %   continuation options passed on.
    %   Implements eq:hh-cost, eq:hh-kkt, eq:hh-newton, eq:hh-tangent and
    %   eq:hh-arclength (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        patches (1, 1) struct
        parameters (1, 1) struct
        options.residual_tolerance (1, 1) double {mustBeFinite, mustBePositive} = ...
            coa.shooting.internal.defaultTolerance("residual")
        options.step_tolerance (1, 1) double {mustBeFinite, mustBePositive} = ...
            coa.shooting.internal.defaultTolerance("step")
        options.continuation (1, 1) struct = struct()
        options.segment (1, 1) struct = struct()
        options.fixed_epoch_index = []
    end

    reference = coa.shooting.packVariables(patches);
    count = size(patches.states, 2);
    variable_count = numel(reference);
    checkOptions(options, count);

    % One defect block per segment, plus the epoch anchor when an epoch is fixed.
    layout = coa.shooting.internal.variableLayout(count);
    constraint_count = layout.constraint_count + ~isempty(options.fixed_epoch_index);
    settings = options;

    % The least-change cost weights (eq:hh-cost).
    settings.weights = coa.shooting.leastChangeWeights(count);

    % The arclength metric measures the shooting variables, not the
    % multipliers, whose scale is arbitrary.
    settings.continuation.metric_mask = [true(variable_count, 1); ...
                                         false(constraint_count, 1)];
    settings.continuation.target = 1;
    settings.continuation.residual_tolerance = settings.residual_tolerance;
    settings.continuation.step_tolerance = settings.step_tolerance;

    problem = struct('template', patches, 'reference', reference, ...
                     'weights', settings.weights, 'parameters', parameters, ...
                     'options', settings.segment);
    if ~isempty(settings.fixed_epoch_index)
        index = settings.fixed_epoch_index;
        problem.constraint_fn = @(variables, epsilon, problem) ...
            fixedEpochConstraints(variables, epsilon, problem, index);
    end
    residual_fn = @(z, epsilon) coa.shooting.kktResidual(z, epsilon, problem);

    [initial, start_info] = correctStart(residual_fn, ...
                                         [reference; zeros(constraint_count, 1)], ...
                                         settings);

    continuation_options = namedargs2cell(settings.continuation);
    [points, attempts, continuation_info] = ...
        coa.shooting.pseudoArclength(residual_fn, initial, 0, continuation_options{:});

    final = points(end).unknowns;
    result = struct('patches', coa.shooting.unpackVariables(final(1:variable_count), ...
                                                            patches), ...
                    'multipliers', final(variable_count + 1:end), ...
                    'path', points, 'log', attempts, ...
                    'converged', continuation_info.converged, ...
                    'reason', continuation_info.reason, ...
                    'start_correction', start_info, 'options', settings);
end

function checkOptions(options, count)
    % Reject a fixed_epoch_index outside the free epochs 2..count and any
    % continuation option that continueHomotopy sets itself.
    if ~isempty(options.fixed_epoch_index)
        validateattributes(options.fixed_epoch_index, {'double'}, ...
                           {'real', 'finite', 'scalar', 'integer', ...
                            '>=', 2, '<=', count}, mfilename, 'fixed_epoch_index');
    end
    reserved = intersect(fieldnames(options.continuation), ...
                         {'metric_mask', 'target', 'residual_tolerance', ...
                          'step_tolerance'});
    if ~isempty(reserved)
        error('coa:shooting:continueHomotopy:InvalidOptions', ...
              'continueHomotopy sets continuation option(s): %s.', ...
              strjoin(reserved, ', '));
    end
end

function [initial, start_info] = correctStart(residual_fn, initial, settings)
    % Newton-correct the reference at epsilon = 0. The reference already
    % satisfies those constraints up to integration error, so one Newton
    % step must reach tolerance; anything else means a bad reference.
    tolerances = {'residual_tolerance', settings.residual_tolerance, ...
                  'step_tolerance', settings.step_tolerance};
    [initial, start_info] = coa.shooting.newtonCorrect(residual_fn, initial, 0, ...
                                                       tolerances{:});
    if ~start_info.converged || start_info.iterations > 1
        error('coa:shooting:continueHomotopy:BadReference', ...
              'Reference correction failed the one-iteration gate: %s (%d steps).', ...
              start_info.reason, start_info.iterations);
    end
end

function [constraints, jacobian, partial] = ...
        fixedEpochConstraints(variables, epsilon, problem, index)
    % Continuity constraints plus the epoch anchor of eq:hh-epoch-anchor.
    [constraints, jacobian, partial] = ...
        coa.shooting.continuityConstraints(variables, epsilon, problem);
    count = size(problem.template.states, 2);
    layout = coa.shooting.internal.variableLayout(count);
    column = layout.epochs(index);
    constraints(end + 1, 1) = variables(column) - problem.template.epochs(index);
    jacobian(end + 1, column) = 1;
    partial(end + 1, 1) = 0;
end
