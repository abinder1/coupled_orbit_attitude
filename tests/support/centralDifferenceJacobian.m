% Copyright (c) 2026 Andrew Binder

function jacobian = centralDifferenceJacobian(f, x)
    % CENTRALDIFFERENCEJACOBIAN Central-difference Jacobian of f at x.
    %   jacobian = centralDifferenceJacobian(f, x) perturbs each element of
    %   the column x by +-1e-6 * max(1, |x_k|) and returns the
    %   numel(f(x)) x numel(x) matrix of (f(x + h) - f(x - h)) / (2 h).
    n = numel(x);
    jacobian = zeros(numel(f(x)), n);

    for k = 1:n
        h = 1e-6 * max(1, abs(x(k)));
        e = zeros(n, 1);
        e(k) = h;
        jacobian(:, k) = (f(x + e) - f(x - e)) / (2 * h);
    end
end
