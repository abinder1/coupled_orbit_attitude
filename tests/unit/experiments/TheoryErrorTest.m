% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        TheoryErrorTest < matlab.unittest.TestCase
    % Tests for tetherDynamicsSupport.springDamper.theoryError, the closed-form
    % critically damped length error of tetherSpringDamperAccelDemo.
    properties (TestParameter)
        % Natural frequencies [1/s]: critically damped, and no spring or damper.
        omega_n_per_s = struct('critical', 2e-3, 'undamped', 0)
    end

    methods (Test)

        function matchesNumericalIntegration(tc, omega_n_per_s)
            % The closed form matches ode45 on e_ddot + 2 w e_dot + w^2 e = 0
            % from the same initial error and rate.
            initial = [5; 0.1];  % [m; m/s]
            result.hours = linspace(0, 2, 41);
            result.length_error_m = [initial(1), zeros(1, 40)];
            result.rate_error_mps = [initial(2), zeros(1, 40)];
            seconds = result.hours * 3600;

            w = omega_n_per_s;
            rhs = @(~, e) [e(2); -2 * w * e(2) - w^2 * e(1)];
            options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
            [~, numerical] = ode45(rhs, seconds, initial, options);

            closed_form = tetherDynamicsSupport.springDamper.theoryError(result, w);
            tc.verifyEqual(closed_form, numerical(:, 1)', 'AbsTol', 1e-8);
        end

    end
end
