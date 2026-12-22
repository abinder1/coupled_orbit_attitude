% Copyright (c) 2026 Andrew Binder

function [residual, jacobian, partial] = foldToy(z, epsilon)
    % FOLDTOY Scalar continuation toy epsilon = 4z(1 - z), folding at z = 1/2.
    %   [residual, jacobian, partial] = toys.foldToy(z, epsilon) returns the
    %   residual epsilon - 4z(1 - z), its sparse derivative in z and its
    %   derivative in epsilon. The fold is at z = 1/2, epsilon = 1.
    residual = epsilon - 4 * z * (1 - z);
    jacobian = sparse(-4 + 8 * z);
    partial = 1;
end
