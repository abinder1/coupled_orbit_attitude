% Copyright (c) 2026 Andrew Binder

function result = convergedResult(patches)
    % CONVERGEDRESULT Two-point continuation result that stays at the patches.
    variables = coa.shooting.packVariables(patches);
    result = struct('converged', true, 'patches', patches, ...
                    'reason', 'target reached');
    result.path = [struct('epsilon', 0, 'unknowns', variables), ...
                   struct('epsilon', 1, 'unknowns', variables)];
    result.options = struct('weights', speye(numel(variables)), ...
                            'residual_tolerance', 1e-11, 'step_tolerance', 1e-10);
    result.log = struct2table(struct('attempt', 1, 'step', 0.1, 'epsilon', 1, ...
                                     'accepted', true, 'residual_evaluations', 2));
end
