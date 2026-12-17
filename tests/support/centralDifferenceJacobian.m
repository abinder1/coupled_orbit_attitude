% Copyright (c) 2026 Andrew Binder

function jacobian = centralDifferenceJacobian(f, x, options)
    % CENTRALDIFFERENCEJACOBIAN Central-difference Jacobian of f at x.
    %   jacobian = centralDifferenceJacobian(f, x) perturbs each element of
    %   the column x by +-1e-6 * max(1, |x_k|) and returns the
    %   numel(f(x)) x numel(x) matrix of (f(x + h) - f(x - h)) / (2 h).
    %   jacobian = centralDifferenceJacobian(f, x, "step", h) uses the same
    %   absolute step h for every element instead. A scalar x gives the
    %   derivative of f as a column.
    arguments
        f (1, 1) function_handle
        x double
        options.step (1, 1) double {mustBePositive}
    end
    n = numel(x);
    jacobian = zeros(numel(f(x)), n);

    for k = 1:n
        if isfield(options, 'step')
            h = options.step;
        else
            h = 1e-6 * max(1, abs(x(k)));
        end
        e = zeros(n, 1);
        e(k) = h;
        jacobian(:, k) = (f(x + e) - f(x - e)) / (2 * h);
    end
end
