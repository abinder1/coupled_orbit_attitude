% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        IntegrateToEndTest < matlab.unittest.TestCase
    % Tests for coa.util.integrateToEnd: the ode113 solution when it reaches
    % the end of the span, and its error when it stops early.

    properties (Constant)
        % ode113 at RelTol 1e-10 bounds only the local error per step, and the
        % global error can grow over the span, so the end state gets 100 times
        % that. Measured: 8e-11 at RelTol 1e-10, and 4e-7 (a failure) at 1e-6.
        end_state_tolerance = 1e-8
    end

    methods (Test)

        function reachesTheEndInEitherDirection(tc)
            % x' = -x from x(0) = 1 must give exp(-t) at the end of a forward
            % and a backward span, to end_state_tolerance at solver RelTol 1e-10.
            decay = @(~, x) -x;
            options = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);

            forward = coa.util.integrateToEnd(decay, [0, 2], 1, options);
            backward = coa.util.integrateToEnd(decay, [0, -1], 1, options);

            tc.verifyEqual(forward.x(end), 2);
            tc.verifyEqual(forward.y(end), exp(-2), "RelTol", tc.end_state_tolerance);
            tc.verifyEqual(backward.y(end), exp(1), "RelTol", tc.end_state_tolerance);
        end

        function rejectsAnEarlyStop(tc)
            % A right-hand side that blows up at t = 0.01 stops ode113 short of
            % 0.02, which must raise the incomplete-propagation error.
            warning_id = 'MATLAB:ode113:IntegrationTolNotMet';
            fixture = matlab.unittest.fixtures.SuppressedWarningsFixture(warning_id);
            tc.applyFixture(fixture);
            failing_rhs = @(t, x) ones(size(x)) ./ (0.01 - t)^2;

            tc.verifyError(@() coa.util.integrateToEnd(failing_rhs, [0, 0.02], 0, ...
                                                       odeset()), ...
                           'coa:util:integrateToEnd:IncompletePropagation');
        end

    end
end
