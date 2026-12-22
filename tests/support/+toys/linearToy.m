% Copyright (c) 2026 Andrew Binder

function [residual, jacobian, partial] = linearToy(z, epsilon)
    % LINEARTOY Two-unknown continuation toy on the straight path z = [2; 50] epsilon.
    %   [residual, jacobian, partial] = toys.linearToy(z, epsilon) returns the
    %   residual z - [2; 50] epsilon, its sparse 2 x 2 identity Jacobian in z
    %   and its derivative in epsilon.
    residual = z - [2; 50] * epsilon;
    jacobian = speye(2);
    partial = [-2; -50];
end
