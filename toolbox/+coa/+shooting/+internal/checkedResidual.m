% Copyright (c) 2026 Andrew Binder

function [residual, jacobian, partial] = checkedResidual(residual_fn, unknowns, epsilon)
    % CHECKEDRESIDUAL Call a homotopy residual and check what it returns.
    %   [residual, jacobian, partial] = coa.shooting.internal.checkedResidual(
    %   residual_fn, unknowns, epsilon) calls residual_fn(unknowns, epsilon)
    %   and checks that the n-by-1 residual, the n-by-n d_unknowns jacobian
    %   and the n-by-1 d_epsilon partial are real and finite, with n =
    %   numel(unknowns). The jacobian is returned sparse. Error messages name
    %   coa.shooting.pseudoArclength, the function whose input this checks.
    arguments
        residual_fn (1, 1) function_handle
        unknowns (:, 1) double
        epsilon (1, 1) double
    end

    [residual, jacobian, partial] = residual_fn(unknowns, epsilon);

    caller = 'pseudoArclength';
    count = numel(unknowns);
    validateattributes(residual, {'double'}, ...
                       {'real', 'finite', 'size', [count, 1]}, caller, 'residual');
    validateattributes(jacobian, {'double'}, ...
                       {'real', 'finite', 'size', [count, count]}, ...
                       caller, 'jacobian');
    validateattributes(partial, {'double'}, ...
                       {'real', 'finite', 'size', [count, 1]}, ...
                       caller, 'epsilon partial');
    jacobian = sparse(jacobian);
end
