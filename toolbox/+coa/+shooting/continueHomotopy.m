% Copyright (c) 2026 Andrew Binder

function result = continueHomotopy(patches, parameters, options)
    % CONTINUEHOMOTOPY Continue a multiple-shooting reference to epsilon = 1.
    %   result = coa.shooting.continueHomotopy(patches, parameters, options)
    %   constructs the weighted KKT problem, checks the reference at epsilon
    %   zero, and runs pseudo-arclength continuation. It returns patches,
    %   multipliers, path, log, converged, reason, start_correction and options.
    %   options.epoch_weight defaults to 1e-3; residual_tolerance and
    %   step_tolerance default to 1e-11 and 1e-10. options.continuation may
    %   set initial_step, max_corrector_iterations, max_steps and progress_fn;
    %   options.segment is passed to coa.shooting.propagateSegment. Output
    %   options include the settings, sparse weights and continuation metric mask.
    %   Implements eq:hh-cost, eq:hh-kkt, eq:hh-newton, eq:hh-tangent and
    %   eq:hh-arclength (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        patches (1, 1) struct
        parameters (1, 1) struct
        options (1, 1) struct = struct()
    end

    reference = coa.shooting.packVariables(patches);
    count = size(patches.states, 2);
    variable_count = numel(reference);
    constraint_count = 7 * (count - 1);
    settings = parseOptions(options);
    diagonal = [ones(6 * count, 1); zeros(count - 1, 1); ...
                settings.epoch_weight * ones(count - 1, 1)];
    settings.weights = spdiags(diagonal, 0, variable_count, variable_count);
    settings.continuation.metric_mask = [true(variable_count, 1); ...
                                         false(constraint_count, 1)];
    settings.continuation.target = 1;
    settings.continuation.residual_tolerance = settings.residual_tolerance;
    settings.continuation.step_tolerance = settings.step_tolerance;
    problem = struct('template', patches, 'reference', reference, ...
                     'weights', settings.weights, 'parameters', parameters, ...
                     'options', settings.segment);
    residual_fn = @(z, epsilon) coa.shooting.kktResidual(z, epsilon, problem);
    initial = [reference; zeros(constraint_count, 1)];
    newton_options = struct('residual_tolerance', settings.residual_tolerance, ...
                            'step_tolerance', settings.step_tolerance);
    [initial, start_info] = coa.shooting.newtonCorrect(residual_fn, initial, 0, ...
                                                       newton_options);
    if ~start_info.converged || start_info.iterations > 1
        error('coa:shooting:continueHomotopy:BadReference', ...
              'Reference correction failed the one-iteration gate: %s (%d steps).', ...
              start_info.reason, start_info.iterations);
    end
    [path, log, continuation_info] = ...
        coa.shooting.pseudoArclength(residual_fn, initial, 0, settings.continuation);
    final = path(end).unknowns;
    result = struct('patches', coa.shooting.unpackVariables(final(1:variable_count), ...
                                                            patches), ...
                    'multipliers', final(variable_count + 1:end), ...
                    'path', path, 'log', log, ...
                    'converged', continuation_info.converged, ...
                    'reason', continuation_info.reason, ...
                    'start_correction', start_info, 'options', settings);
end

function settings = parseOptions(options)
    settings = struct('epoch_weight', 1e-3, 'residual_tolerance', 1e-11, ...
                      'step_tolerance', 1e-10, 'segment', struct(), ...
                      'continuation', struct('initial_step', 0.02, ...
                                             'max_corrector_iterations', 6, ...
                                             'max_steps', 1000, ...
                                             'progress_fn', []));
    unknown = setdiff(fieldnames(options), fieldnames(settings));
    if ~isempty(unknown)
        error('coa:shooting:continueHomotopy:InvalidOptions', ...
              'Unknown option field(s): %s.', strjoin(unknown, ', '));
    end
    names = fieldnames(options);
    for k = 1:numel(names)
        if ~strcmp(names{k}, 'continuation')
            settings.(names{k}) = options.(names{k});
        end
    end
    validateattributes(settings.epoch_weight, {'double'}, ...
                       {'real', 'finite', 'scalar', 'positive'}, ...
                       mfilename, 'options.epoch_weight');
    validateattributes(settings.residual_tolerance, {'double'}, ...
                       {'real', 'finite', 'scalar', 'positive'}, ...
                       mfilename, 'options.residual_tolerance');
    validateattributes(settings.step_tolerance, {'double'}, ...
                       {'real', 'finite', 'scalar', 'positive'}, ...
                       mfilename, 'options.step_tolerance');
    validateattributes(settings.segment, {'struct'}, {'scalar'}, ...
                       mfilename, 'options.segment');
    if isfield(options, 'continuation')
        validateattributes(options.continuation, {'struct'}, {'scalar'}, ...
                           mfilename, 'options.continuation');
        names = fieldnames(options.continuation);
        unknown = setdiff(names, fieldnames(settings.continuation));
        if ~isempty(unknown)
            error('coa:shooting:continueHomotopy:InvalidOptions', ...
                  'Unknown continuation option field(s): %s.', strjoin(unknown, ', '));
        end
        for k = 1:numel(names)
            settings.continuation.(names{k}) = options.continuation.(names{k});
        end
    end
end
