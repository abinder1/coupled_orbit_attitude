% Copyright (c) 2026 Andrew Binder

function [residual, d_unknowns, d_epsilon, info] = ...
        kktResidual(unknowns, epsilon, problem)
    % KKTRESIDUAL Evaluate the KKT residual and Gauss-Newton derivatives.
    %   [residual, d_unknowns, d_epsilon, info] = coa.shooting.kktResidual(
    %   unknowns, epsilon, problem) evaluates [gradient + Dc' lambda; c].
    %   unknowns is [x; lambda]: the packed shooting variables followed by
    %   one multiplier per constraint. d_unknowns is the sparse KKT matrix
    %   [hessian, Dc'; Dc, 0], d_epsilon is [0; dc/d_epsilon], and info holds
    %   cost, constraint_norm and stationarity_norm. The default least-change
    %   cost uses gradient = W (x - x_ref) and hessian = W.
    %   The default problem contains reference, weights, template, parameters
    %   and options. Alternatively, problem.cost_fn(variables) returns the
    %   cost gradient, sparse symmetric Hessian and scalar cost, and
    %   problem.variable_count gives the number of shooting variables; reference
    %   and weights are not used in that mode. An optional constraint_fn has the
    %   continuityConstraints signature.
    %   The derivatives omit the constraint Hessian and the mixed derivative
    %   of the constraint Jacobian with respect to epsilon. A custom cost is
    %   assumed to have no explicit epsilon dependence.
    %   Implements eq:hh-kkt (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        unknowns (:, 1) double {mustBeReal, mustBeFinite}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        problem (1, 1) struct
    end

    custom_cost = isfield(problem, 'cost_fn');
    if custom_cost
        cost_fn = problem.cost_fn;
        validateattributes(cost_fn, {'function_handle'}, {'scalar'}, mfilename, ...
                           'problem.cost_fn');
        count = problem.variable_count;
        validateattributes(count, {'double'}, ...
                           {'real', 'finite', 'scalar', 'integer', 'positive'}, ...
                           mfilename, 'problem.variable_count');
    else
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
    if custom_cost
        if nargout > 3
            [gradient, hessian, cost] = cost_fn(variables);
        elseif nargout > 1
            [gradient, hessian] = cost_fn(variables);
        else
            gradient = cost_fn(variables);
        end
        if ~isa(gradient, 'double') || ~isreal(gradient) || ...
                ~isequal(size(gradient), [count, 1]) || any(~isfinite(gradient))
            error('coa:shooting:kktResidual:InvalidCost', ...
                  'The cost gradient must be a finite real variable-count column.');
        end
        if nargout > 1 && ...
                (~isa(hessian, 'double') || ~isreal(hessian) || ...
                 ~issparse(hessian) || ...
                 ~isequal(size(hessian), [count, count]) || ...
                 any(~isfinite(nonzeros(hessian))) || ~isequal(hessian, hessian.'))
            error('coa:shooting:kktResidual:InvalidCost', ...
                  'The cost Hessian must be finite, real, sparse and symmetric.');
        end
        if nargout > 3 && ...
                (~isa(cost, 'double') || ~isreal(cost) || ~isscalar(cost) || ...
                 ~isfinite(cost))
            error('coa:shooting:kktResidual:InvalidCost', ...
                  'The cost must be a finite real scalar.');
        end
        stationarity = gradient + jacobian.' * multipliers;
    else
        displacement = variables - reference;
        stationarity = weights * displacement + jacobian.' * multipliers;
    end
    residual = [stationarity; constraints];
    if nargout > 1
        if custom_cost
            d_unknowns = [hessian, jacobian.'; jacobian, sparse(constraint_count, ...
                                                                constraint_count)];
        else
            d_unknowns = [weights, jacobian.'; jacobian, sparse(constraint_count, ...
                                                                constraint_count)];
        end
    end
    if nargout > 2
        d_epsilon = [zeros(count, 1); partial];
    end
    if nargout > 3
        if ~custom_cost
            cost = 0.5 * (displacement.' * weights * displacement);
        end
        info = struct('cost', cost, ...
                      'constraint_norm', norm(constraints, Inf), ...
                      'stationarity_norm', norm(stationarity, Inf));
    end
end
