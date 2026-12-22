% Copyright (c) 2026 Andrew Binder

function jacobian = centralDifferenceJacobian(f, x, options)
    % CENTRALDIFFERENCEJACOBIAN Central-difference Jacobian of f at x.
    %   jacobian = centralDifferenceJacobian(f, x, "step", h) perturbs each
    %   element of the column x by +-h and returns the numel(f(x)) x numel(x)
    %   matrix of (f(x + h) - f(x - h)) / (2 h). A scalar x gives the
    %   derivative of f as a column. Compare it with an analytic Jacobian to
    %   centralDifferenceTolerance(f, x, "step", h).
    arguments
        f (1, 1) function_handle
        x double
        options.step (1, 1) double {mustBePositive}
    end
    if ~isfield(options, 'step')
        error('centralDifferenceJacobian:MissingStep', ...
              'Give the step: "step", h.');
    end
    h = options.step;
    n = numel(x);
    jacobian = zeros(numel(f(x)), n);

    for k = 1:n
        e = zeros(n, 1);
        e(k) = h;
        jacobian(:, k) = (f(x + e) - f(x - e)) / (2 * h);
    end
end
