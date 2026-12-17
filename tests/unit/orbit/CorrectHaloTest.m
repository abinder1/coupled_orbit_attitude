% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        CorrectHaloTest < matlab.unittest.TestCase
    % Tests for coa.orbit.correctHalo (eq:hh-halo-correction).
    methods (Test)

        function correctsScenarioHaloAndClosesFullPeriod(tc)
            % The scenario halo corrects to tolerance, keeps x_0, and closes after one
            % full period.
            config = coa.sim.ScenarioConfig();
            guess = config.halo_state;
            mu = coa.orbit.earthMoonMassRatio();
            period_guess = config.halo_period;

            [state_0, period, info] = ...
                coa.orbit.correctHalo(guess, period_guess, mu);
            tc.verifyEqual(state_0(1), guess(1));
            tc.verifyEqual(state_0([2, 4, 6]), zeros(3, 1));
            tc.verifyLessThan(info.final_residual, 1e-12);
            tc.verifySize(info.residual_history, [info.iterations + 1, 1]);
            tc.verifyEqual(info.residual_history(end), info.final_residual);
            tc.verifyLessThan(abs(period - period_guess), 1e-6);

            solver_options = odeset('AbsTol', 1e-13, 'RelTol', 1e-13);
            solution = ode113(@(~, state) cr3bpDerivative(state, mu), ...
                              [0, period], state_0, solver_options);
            return_error = norm(solution.y(:, end) - state_0, Inf);
            tc.verifyLessThan(return_error, 1e-10);
        end

        function convergesAtDe440MassRatio(tc)
            % The same seed also converges at the DE440 mass ratio.
            config = coa.sim.ScenarioConfig();
            earth_gm = 398600.435507;
            moon_gm = 4902.800118;
            mu_de440 = moon_gm / (earth_gm + moon_gm);
            guess = config.halo_state;
            period_guess = config.halo_period;
            [~, ~, info] = coa.orbit.correctHalo(guess, period_guess, mu_de440);

            tc.verifyLessThan(info.final_residual, 1e-12);
        end

    end
end
