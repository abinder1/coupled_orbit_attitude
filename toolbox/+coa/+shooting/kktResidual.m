% Copyright (c) 2026 Andrew Binder

function [residual, d_unknowns, d_epsilon, info] = ...
        kktResidual(unknowns, epsilon, problem)
    % KKTRESIDUAL Evaluate the KKT residual and Gauss-Newton derivatives.
    %   [residual, d_unknowns, d_epsilon, info] = coa.shooting.kktResidual(
    %   unknowns, epsilon, problem) evaluates the stationarity and constraint
    %   rows [W (x - x_ref) + Dc' lambda; c] of the weighted least-change
    %   problem. unknowns is [x; lambda]: the packed shooting variables
    %   followed by one multiplier per constraint. d_unknowns is the sparse
    %   KKT matrix [W, Dc'; Dc, 0], d_epsilon is [0; dc/d_epsilon], and info
    %   holds cost, constraint_norm and stationarity_norm.
    %   problem contains reference, weights, template, parameters and options.
    %   An optional constraint_fn has the continuityConstraints signature.
    %   The derivatives omit the constraint Hessian and the mixed derivative
    %   of the constraint Jacobian with respect to epsilon.
    %   Implements eq:hh-cost, eq:hh-kkt (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        unknowns (:, 1) double {mustBeReal, mustBeFinite}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        problem (1, 1) struct
    end

    reference = problem.reference;
    validateattributes(reference, {'double'}, ...
                       {'real', 'finite', 'column', 'nonempty'}, mfilename, ...
                       'problem.reference');
    count = numel(reference);
    weights = problem.weights;
    validateattributes(weights, {'double'}, ...
                       {'real', 'finite', 'size', [count, count]}, mfilename, ...
                       'problem.weights');
    diagonal_weights = spdiags(diag(weights), 0, count, count);
    if ~issparse(weights) || nnz(weights - diagonal_weights) || ...
            any(diag(weights) < 0)
        error('coa:shooting:kktResidual:InvalidWeights', ...
              'Weights must be a sparse, nonnegative diagonal matrix.');
    end
    if numel(unknowns) <= count
        error('coa:shooting:kktResidual:InvalidUnknowns', ...
              'Unknowns must contain variables followed by multipliers.');
    end
    variables = unknowns(1:count);
    multipliers = unknowns(count + 1:end);
    constraint_fn = @coa.shooting.continuityConstraints;
    if isfield(problem, 'constraint_fn')
        constraint_fn = problem.constraint_fn;
        validateattributes(constraint_fn, {'function_handle'}, {'scalar'}, ...
                           mfilename, 'problem.constraint_fn');
    end
    [constraints, jacobian, partial] = ...
        constraint_fn(variables, epsilon, problem.template, ...
                      problem.parameters, problem.options);
    constraint_count = numel(multipliers);
    validateattributes(constraints, {'double'}, ...
                       {'real', 'finite', 'size', [constraint_count, 1]}, ...
                       mfilename, 'constraints');
    validateattributes(jacobian, {'double'}, ...
                       {'real', 'finite', 'size', [constraint_count, count]}, ...
                       mfilename, 'constraint_jacobian');
    validateattributes(partial, {'double'}, ...
                       {'real', 'finite', 'size', [constraint_count, 1]}, ...
                       mfilename, 'constraint_epsilon_partial');
    jacobian = sparse(jacobian);
    displacement = variables - reference;
    stationarity = weights * displacement + jacobian.' * multipliers;
    residual = [stationarity; constraints];
    if nargout > 1
        d_unknowns = [weights, jacobian.'; jacobian, sparse(constraint_count, ...
                                                            constraint_count)];
    end
    if nargout > 2
        d_epsilon = [zeros(count, 1); partial];
    end
    if nargout > 3
        info = struct('cost', 0.5 * (displacement.' * weights * displacement), ...
                      'constraint_norm', norm(constraints, Inf), ...
                      'stationarity_norm', norm(stationarity, Inf));
    end
end
