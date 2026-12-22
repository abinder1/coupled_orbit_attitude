% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        KalmanBucyFixedStepTest < matlab.unittest.TestCase
    % Tests for coa.filter.kalmanBucy.splitStep and
    % coa.filter.kalmanBucy.eulerMaruyama (eq:kb-split, eq:kb-euler-maruyama):
    % an exact solution without dynamics, and the expected order of convergence.
    methods (Test)

        function splitStepIsExactWithoutDynamics(tc)
            % eq:kb-split: with no dynamics or process noise, the exact
            % measurement step makes the method exact for any step, matching
            % P = (P0^-1 + t H' R^-1 H)^-1, x = P (P0^-1 x0 + H' R^-1 z(t)).
            rng(17, 'twister');
            n = 3;
            H = eye(n);
            R = diag([0.2, 0.5, 1.0]);
            P0 = diag([1e6, 50, 2]);
            x0 = [1; -2; 0.5];
            dynamics = @(~, x) deal(zeros(n, 1), zeros(n), zeros(n));
            model = @(x) deal(H * x, H, R);
            grid = linspace(0, 2, 41);
            path = cumsum([zeros(n, 1), sqrt(diff(grid)) .* randn(n, 40)], 2);
            interpolant = griddedInterpolant(grid, path', 'linear');
            record = @(t) deal(interpolant(t)', zeros(n, 1));
            times = [0, 0.4, 1, 1.6, 2];

            [x, P, info] = coa.filter.kalmanBucy.splitStep(times, x0, P0, record, ...
                                                           dynamics, model, 0.2);
            for k = 1:numel(times)
                expected_P = inv(inv(P0) + times(k) * (H' / R * H));
                expected_x = expected_P * (P0 \ x0 + H' / R * interpolant(times(k))');
                tc.verifyEqual(P(:, :, k), expected_P, 'RelTol', 1e-9);
                tc.verifyEqual(x(:, k), expected_x, 'AbsTol', 1e-9);
            end
            tc.verifyEqual(info.nsteps, 10);
        end

        function splitStepIsSecondOrder(tc)
            % eq:kb-split: Strang splitting halves the step and quarters the
            % error, against a tight robust-form reference.
            [x_reference, P_reference, solve] = doubleIntegratorConvergence();
            [x1, P1] = solve(@coa.filter.kalmanBucy.splitStep, 0.2);
            [x2, P2] = solve(@coa.filter.kalmanBucy.splitStep, 0.1);
            ratio_x = norm(x1 - x_reference) / norm(x2 - x_reference);
            ratio_P = norm(P1 - P_reference) / norm(P2 - P_reference);
            tc.verifyGreaterThan([ratio_x, ratio_P], 3);
            tc.verifyLessThan([ratio_x, ratio_P], 5);
        end

        function eulerMaruyamaIsFirstOrder(tc)
            % eq:kb-euler-maruyama: halving the step halves the error.
            [x_reference, P_reference, solve] = doubleIntegratorConvergence();
            [x1, P1] = solve(@coa.filter.kalmanBucy.eulerMaruyama, 0.02);
            [x2, P2] = solve(@coa.filter.kalmanBucy.eulerMaruyama, 0.01);
            ratio_x = norm(x1 - x_reference) / norm(x2 - x_reference);
            ratio_P = norm(P1 - P_reference) / norm(P2 - P_reference);
            tc.verifyGreaterThan([ratio_x, ratio_P], 1.6);
            tc.verifyLessThan([ratio_x, ratio_P], 2.5);
        end

        function eulerMaruyamaDivergesForLargePrior(tc)
            % An explicit step far above 2 / (P / R) leaves the positive
            % definite cone and errors instead of returning garbage.
            dynamics = @(~, ~) deal(0, 0, 0.3);
            model = @(x) deal(x, 1, 0.05);
            record = @(~) deal(0, 0);
            run = @() coa.filter.kalmanBucy.eulerMaruyama([0, 1], 1, 1e4, record, ...
                                                          dynamics, model, 0.01);
            tc.verifyError(run, 'coa:filter:kalmanBucy:Diverged');
        end

        function fixedStepRejectsOffGridTimes(tc)
            % Output times must lie on the step grid.
            dynamics = @(~, ~) deal(0, 0, 0.1);
            model = @(x) deal(x, 1, 1);
            record = @(~) deal(0, 0);
            run = @() coa.filter.kalmanBucy.splitStep([0, 0.25, 1], 0, 1, record, ...
                                                      dynamics, model, 0.1);
            tc.verifyError(run, 'coa:filter:kalmanBucy:StepGrid');
        end

    end

end

function [x_reference, covariance_reference, solve] = doubleIntegratorConvergence()
    % Double integrator with position measurements and a smooth record
    % z~(t) = 1 - cos t, over 10 time units; the reference is the robust
    % covariance form at tight tolerance.
    q = 0.04;
    r = 0.5;
    jacobian = [0, 1; 0, 0];
    dynamics = @(~, x) deal(jacobian * x, jacobian, diag([0, q]));
    model = @(x) deal(x(1), [1, 0], r);
    record = @(t) deal(1 - cos(t), 0);
    x0 = [0.5; -0.2];
    initial_covariance = diag([1, 0.5]);
    times = [0, 10];
    tight = odeset('RelTol', 1e-12, 'AbsTol', 1e-14);
    [x, covariance] = coa.filter.kalmanBucy.runFilter(times, x0, initial_covariance, ...
                                                      record, dynamics, model, 100, ...
                                                      'steady_options', tight);
    x_reference = x(:, end);
    covariance_reference = covariance(:, :, end);
    solve = @(method, step) lastOf(method, times, x0, initial_covariance, record, ...
                                   dynamics, model, step);
end

function [x, covariance] = lastOf(method, times, x0, initial_covariance, record, ...
                                  dynamics, model, step)
    % Final estimate and covariance of a fixed-step method.
    %| pragma Justify(metric, "parameters", "filter inputs");
    [states, covariances] = method(times, x0, initial_covariance, record, ...
                                   dynamics, model, step);
    x = states(:, end);
    covariance = covariances(:, :, end);
end
