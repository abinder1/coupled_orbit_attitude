% Copyright (c) 2026 Andrew Binder

function tolerance = centralDifferenceTolerance(f, x, options)
    % CENTRALDIFFERENCETOLERANCE Error bound of a centralDifferenceJacobian entry.
    %   tolerance = centralDifferenceTolerance(f, x, "step", h) is the
    %   absolute tolerance for comparing an analytic Jacobian of f at the
    %   column x with centralDifferenceJacobian(f, x, "step", h). A central
    %   difference errs by h^2 / 6 * |f'''| (truncation) plus noise * |f| / h
    %   (each evaluation of f is off by noise * |f|), so this returns
    %   safety * (h^2 / 6 * third + noise * scale / h) with
    %     scale  max(1, |f(x)|) over f's outputs: the models here are
    %            nondimensional, with terms near 1 that cancel inside f;
    %     third  the largest |f'''| along any coordinate, from a third
    %            difference with step 1e-3 (a size, not a bound);
    %     safety 10, since scale and third are sizes, not bounds, and
    %            rounding grows with the operations inside f.
    %   tolerance = centralDifferenceTolerance(..., "noise", r) uses r, the
    %   relative error of one evaluation of f, in place of eps. When f
    %   integrates, pass its ODE tolerance: ode113 controls local error, so
    %   that is an estimate of the noise, not a bound.
    arguments
        f (1, 1) function_handle
        x (:, 1) double
        options.step (1, 1) double {mustBePositive}
        options.noise (1, 1) double {mustBePositive} = eps
    end
    if ~isfield(options, 'step')
        error('centralDifferenceTolerance:MissingStep', ...
              'Give the step centralDifferenceJacobian used: "step", h.');
    end
    safety = 10;
    third_step = 1e-3;

    scale = max(1, norm(f(x), Inf));

    % Third difference along each coordinate: f''' * third_step^3 * 2.
    third = 0;
    for k = 1:numel(x)
        e = zeros(numel(x), 1);
        e(k) = third_step;
        difference = f(x + 2 * e) - 2 * f(x + e) + 2 * f(x - e) - f(x - 2 * e);
        third = max(third, norm(difference, Inf) / (2 * third_step^3));
    end

    truncation = options.step^2 / 6 * third;
    rounding = options.noise * scale / options.step;
    tolerance = safety * (truncation + rounding);
end
