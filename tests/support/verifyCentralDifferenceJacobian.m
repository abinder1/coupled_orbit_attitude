% Copyright (c) 2026 Andrew Binder

function verifyCentralDifferenceJacobian(tc, jacobian, f, x, options)
    % VERIFYCENTRALDIFFERENCEJACOBIAN Check an analytic Jacobian by central differences.
    %   verifyCentralDifferenceJacobian(tc, jacobian, f, x, "step", h) verifies
    %   that jacobian matches centralDifferenceJacobian(f, x, "step", h) to
    %   centralDifferenceTolerance(f, x, "step", h), on the test case tc.
    %   "noise", r passes the relative error of one evaluation of f on to
    %   centralDifferenceTolerance.
    arguments
        tc (1, 1) matlab.unittest.TestCase
        jacobian double
        f (1, 1) function_handle
        x (:, 1) double
        options.step (1, 1) double {mustBePositive}
        options.noise (1, 1) double {mustBePositive} = eps
    end
    if ~isfield(options, 'step')
        error('verifyCentralDifferenceJacobian:MissingStep', ...
              'Give the finite-difference step: "step", h.');
    end
    numeric = centralDifferenceJacobian(f, x, "step", options.step);
    tolerance = centralDifferenceTolerance(f, x, "step", options.step, ...
                                           "noise", options.noise);
    tc.verifyEqual(full(jacobian), numeric, "AbsTol", tolerance);
end
