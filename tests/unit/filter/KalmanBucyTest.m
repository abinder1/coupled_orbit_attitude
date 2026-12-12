% Copyright (c) 2026 Andrew Binder

classdef KalmanBucyTest < matlab.unittest.TestCase
    % Tests for coa.filter.kalmanBucyRate, the robust right-hand sides
    % (kalmanBucyRobust, kalmanBucyInformation, kalmanBucySquareRoot,
    % kalmanBucyHamiltonian), coa.filter.kalmanBucyFilter and the fixed-step
    % methods coa.filter.kalmanBucySplitStep and
    % coa.filter.kalmanBucyEulerMaruyama (eq:riccati, eq:kb-robust,
    % eq:kb-algebraic, eq:kb-information, eq:kb-information-robust,
    % eq:kb-sqrt, eq:kb-hamiltonian, eq:kb-split, eq:kb-euler-maruyama). Each
    % check compares against a result derived independently of the method:
    % closed-form Riccati solutions, the exact information-form solution,
    % direct ode15s integration of the non-robust filter equations, and the
    % expected order of convergence.
    properties (TestParameter)
        % Every transient form with a stiff and a nonstiff solver.
        transient = struct('covariance_ode15s', {{"covariance", @ode15s}}, ...
                           'covariance_ode45', {{"covariance", @ode45}}, ...
                           'information_ode15s', {{"information", @ode15s}}, ...
                           'information_ode45', {{"information", @ode45}}, ...
                           'square_root_ode15s', {{"square_root", @ode15s}}, ...
                           'square_root_ode45', {{"square_root", @ode45}}, ...
                           'hamiltonian_ode15s', {{"hamiltonian", @ode15s}}, ...
                           'hamiltonian_ode45', {{"hamiltonian", @ode45}})
    end

    methods (TestMethodSetup)

        function addPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function rateMatchesRiccatiFormula(tc)
            % eq:riccati term by term, and K = P H' R^-1, on random matrices.
            rng(3, 'twister');
            n = 5;
            m = 2;
            A = randn(n);
            P = A * A' + eye(n);
            F = randn(n);
            B = randn(n, 2);
            W = B * B';
            H = randn(m, n);
            C = randn(m);
            R = C * C' + eye(m);
            f = randn(n, 1);
            dynamics = @(~, ~) deal(f, F, W);
            model = @(x) deal(H * x, H, R);

            [rate, P_dot, K] = coa.filter.kalmanBucyRate(0, randn(n, 1), P, ...
                                                         dynamics, model);
            expected = F * P + P * F' + W - P * H' / R * H * P;
            tc.verifyEqual(rate, f);
            tc.verifyEqual(P_dot, expected, 'AbsTol', 1e-12);
            tc.verifyEqual(K, P * H' / R, 'AbsTol', 1e-12);
            tc.verifyEqual(P_dot, P_dot');
        end

        function informationRateIsDerivativeOfInverse(tc)
            % eq:kb-information: d(P^-1)/dt = -P^-1 P-dot P^-1 for the Riccati P-dot,
            % and the robust information state recovers the same estimate.
            rng(5, 'twister');
            n = 4;
            A = randn(n);
            P = A * A' + eye(n);
            F = randn(n);
            B = randn(n, 2);
            W = B * B';
            H = randn(2, n);
            R = diag([0.3, 0.7]);
            x = randn(n, 1);
            f = randn(n, 1);
            dynamics = @(~, ~) deal(f, F, W);
            model = @(y) deal(H * y, H, R);
            z = randn(2, 1);
            c = randn(2, 1);
            record = @(~) deal(z, c);

            information = inv(P);
            eta = information * x - H' / R * z;
            packed = [eta; information(:)];
            [rate, state, covariance] = ...
                coa.filter.kalmanBucyInformation(0, packed, record, dynamics, model);
            [~, P_dot] = coa.filter.kalmanBucyRate(0, x, P, dynamics, model);
            tc.verifyEqual(state, x, 'AbsTol', 1e-10);
            tc.verifyEqual(covariance, P, 'AbsTol', 1e-10);
            tc.verifyEqual(reshape(rate(n + 1:end), n, n), ...
                           -information * P_dot * information, 'AbsTol', 1e-10);

            % Robust-state rates agree: d(I x)/dt from both forms, using the
            % covariance form's xi-dot and K-dot to build x-dot.
            K = P * H' / R;
            xi = x - K * z;
            robust = coa.filter.kalmanBucyRobust(0, [xi; P(:)], record, ...
                                                 dynamics, model);
            K_dot = P_dot * H' / R;
            % x-dot excluding dz: xi-dot + K-dot z~ + K c (since dz~ = dz - c dt).
            x_dot = robust(1:n) + K_dot * z + K * c;
            y_dot = -information * P_dot * information * x + information * x_dot;
            tc.verifyEqual(rate(1:n) + H' / R * c, y_dot, 'AbsTol', 1e-9);
        end

        function scalarCovarianceMatchesAnalyticRiccati(tc, transient)
            % p-dot = q - p^2 / r from a large prior, through the solver switch,
            % with the same form in both phases.
            q = 0.3;
            r = 0.05;
            p0 = 1e4;
            dynamics = @(~, ~) deal(0, 0, q);
            model = @(x) deal(x, 1, r);
            record = @(~) deal(0, 0);
            times = linspace(0, 5, 51);

            [form, solver] = transient{:};
            [~, P, info] = coa.filter.kalmanBucyFilter(times, 1, p0, record, ...
                                                       dynamics, model, 10, ...
                                                       'transient_form', form, ...
                                                       'transient_solver', solver, ...
                                                       'steady_form', form);
            s = sqrt(q * r);
            a = sqrt(q / r);
            expected = s * (p0 + s * tanh(a * times)) ./ (s + p0 * tanh(a * times));
            tc.verifyEqual(squeeze(P)', expected, 'RelTol', 1e-7);
            tc.verifyGreaterThan(info.switch_time, 0);
            tc.verifyLessThan(info.switch_time, times(end));
        end

        function estimateMatchesInformationFormForNoisyRecord(tc, transient)
            % Without dynamics or process noise the information form is exact:
            % P = (P0^-1 + t H' R^-1 H)^-1 and x = P (P0^-1 x0 + H' R^-1 z(t)),
            % for any continuous record, here a rough random walk.
            rng(7, 'twister');
            n = 3;
            H = eye(n);
            R = diag([0.2, 0.5, 1.0]);
            P0 = diag([1e3, 50, 2]);
            x0 = [1; -2; 0.5];
            dynamics = @(~, x) deal(zeros(n, 1), zeros(n), zeros(n));
            model = @(x) deal(H * x, H, R);
            grid = linspace(0, 2, 401);
            path = cumsum([zeros(n, 1), sqrt(diff(grid)) .* randn(n, 400)], 2) + ...
                   [0.3; 0.1; -0.2] * grid;
            interpolant = griddedInterpolant(grid, path', 'linear');
            record = @(t) deal(interpolant(t)', zeros(n, 1));
            times = [0, 0.37, 1, 1.613, 2];
            options = odeset('MaxStep', 0.005);

            [x, P] = coa.filter.kalmanBucyFilter(times, x0, P0, record, dynamics, ...
                                                 model, 5, ...
                                                 'transient_form', transient{1}, ...
                                                 'transient_solver', transient{2}, ...
                                                 'steady_form', transient{1}, ...
                                                 'transient_options', options, ...
                                                 'steady_options', options, ...
                                                 'breakpoints', grid);
            for k = 1:numel(times)
                information = inv(P0) + times(k) * (H' / R * H);
                expected_P = inv(information);
                expected_x = expected_P * (P0 \ x0 + H' / R * interpolant(times(k))');
                tc.verifyEqual(P(:, :, k), expected_P, 'RelTol', 1e-7);
                tc.verifyEqual(x(:, k), expected_x, 'AbsTol', 1e-7);
            end
        end

        function doubleIntegratorReachesAlgebraicRiccati(tc)
            % Steady state of eq:riccati is the closed-form ARE solution
            % (eq:kb-algebraic) for a double integrator with position fixes.
            q = 4e-3;
            r = 0.5;
            F = [0, 1; 0, 0];
            dynamics = @(~, x) deal(F * x, F, diag([0, q]));
            model = @(x) deal(x(1), [1, 0], r);
            record = @(~) deal(0, 0);

            [~, P] = coa.filter.kalmanBucyFilter([0, 200], [0; 0], ...
                                                 diag([100, 10]), record, ...
                                                 dynamics, model, 1);
            expected = [sqrt(2) * q^(1 / 4) * r^(3 / 4), sqrt(q * r); ...
                        sqrt(q * r), sqrt(2) * q^(3 / 4) * r^(1 / 4)];
            tc.verifyEqual(P(:, :, end), expected, 'RelTol', 1e-6);
        end

        function robustFormMatchesDirectTetherIntegration(tc, transient)
            % For a smooth record the filter is an ordinary ODE,
            % x-dot = f + K (z-dot - h), which ode15s integrates directly. The
            % robust form, with a re-referenced record, must reproduce it on
            % the 18-state tethered model.
            [x0, P0, dynamics, model, scales] = tetherFixture();
            duration = 300 / scales.time_s;

            % Truth starts 1 km off the estimate; the record adds a smooth
            % 5 m wobble so the innovation is nonzero throughout.
            truth0 = x0 + [1; -0.5; 0.2; zeros(15, 1)] / scales.length_km;
            [~, H, ~] = model(x0);
            wobble = @(t) 5e-3 / scales.length_km * sin(40 * pi * t / duration) * ...
                     ones(9, 1);
            wobble_rate = @(t) 5e-3 / scales.length_km * 40 * pi / duration * ...
                          cos(40 * pi * t / duration) * ones(9, 1);
            ode_options = odeset('RelTol', 1e-12, 'AbsTol', 1e-15);
            truth = ode113(@(t, x) dynamics(t, x), [0, duration], truth0, ode_options);
            reference = ode113(@(t, x) dynamics(t, x), [0, duration], x0, ...
                               ode_options);
            measured_rate = @(t) H * deval(truth, t) + wobble_rate(t);

            % Direct: integrate x-dot = f + K (z-dot - h) and the Riccati ODE.
            direct_rhs = @(t, y) directRhs(t, y, measured_rate, dynamics, model);
            times = linspace(0, duration, 7);
            direct = ode15s(direct_rhs, [0, duration], [x0; P0(:)], ...
                            odeset('RelTol', 1e-11, ...
                                   'AbsTol', [1e-13 * ones(18, 1); ...
                                              1e-28 * ones(324, 1)]));

            % Robust: z~(t) = int (H x_truth - H x_ref) dt + wobble(t) - wobble(0).
            gap = ode113(@(t, y) H * (deval(truth, t) - deval(reference, t)), ...
                         [0, duration], zeros(9, 1), ...
                         odeset('RelTol', 1e-12, 'AbsTol', 1e-18));
            record = @(t) deal(deval(gap, t) + wobble(t) - wobble(0), ...
                               H * deval(reference, t));
            [form, solver] = transient{:};
            [x, P, info] = coa.filter.kalmanBucyFilter(times, x0, P0, record, ...
                                                       dynamics, model, ...
                                                       scales.time_s, ...
                                                       'transient_form', form, ...
                                                       'transient_solver', solver);

            expected = deval(direct, times);
            position_m = scales.length_km * 1e3;
            tc.verifyEqual(x(1:9, :) * position_m, expected(1:9, :) * position_m, ...
                           'AbsTol', 1e-3);
            for k = 1:numel(times)
                expected_P = reshape(expected(19:end, k), 18, 18);
                tc.verifyEqual(P(:, :, k), (expected_P + expected_P') / 2, ...
                               'RelTol', 1e-5, 'AbsTol', 1e-22);
            end
            tc.verifyGreaterThan(info.switch_time, 0);
        end

        function squareRootRateReproducesRiccati(tc)
            % eq:kb-sqrt: S-dot S' + S S-dot' is the Riccati rate, and the
            % robust state rate matches the covariance form's.
            [n, P, dynamics, model, record, x] = randomProblem(11);
            S = chol(P, 'lower') * orth(randn(n));
            [~, H, R] = model(x);
            [z, ~] = record(0);
            xi = x - P * H' / R * z;

            [rate, state, covariance] = ...
                coa.filter.kalmanBucySquareRoot(0, [xi; S(:)], record, dynamics, model);
            S_dot = reshape(rate(n + 1:end), n, n);
            [~, P_dot] = coa.filter.kalmanBucyRate(0, x, P, dynamics, model);
            robust = coa.filter.kalmanBucyRobust(0, [xi; P(:)], record, ...
                                                 dynamics, model);
            tc.verifyEqual(state, x, 'AbsTol', 1e-10);
            tc.verifyEqual(covariance, P, 'AbsTol', 1e-10);
            tc.verifyEqual(S_dot * S' + S * S_dot', P_dot, 'AbsTol', 1e-10);
            tc.verifyEqual(rate(1:n), robust(1:n), 'AbsTol', 1e-10);
        end

        function hamiltonianRateReproducesRiccati(tc)
            % eq:kb-hamiltonian: d(Y X^-1)/dt = (Y-dot - P X-dot) X^-1 is the
            % Riccati rate for any invertible X, and the robust state rate
            % matches the covariance form's.
            [n, P, dynamics, model, record, x] = randomProblem(13);
            X = eye(n) + 0.3 * randn(n);
            Y = P * X;
            [~, H, R] = model(x);
            [z, ~] = record(0);
            xi = x - P * H' / R * z;

            packed = [xi; X(:); Y(:)];
            [rate, state, covariance] = ...
                coa.filter.kalmanBucyHamiltonian(0, packed, record, dynamics, model);
            X_dot = reshape(rate(n + 1:n + n^2), n, n);
            Y_dot = reshape(rate(n + n^2 + 1:end), n, n);
            [~, P_dot] = coa.filter.kalmanBucyRate(0, x, P, dynamics, model);
            robust = coa.filter.kalmanBucyRobust(0, [xi; P(:)], record, ...
                                                 dynamics, model);
            tc.verifyEqual(state, x, 'AbsTol', 1e-10);
            tc.verifyEqual(covariance, P, 'AbsTol', 1e-10);
            tc.verifyEqual((Y_dot - P * X_dot) / X, P_dot, 'AbsTol', 1e-9);
            tc.verifyEqual(rate(1:n), robust(1:n), 'AbsTol', 1e-10);
        end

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

            [x, P, info] = coa.filter.kalmanBucySplitStep(times, x0, P0, record, ...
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
            [x1, P1] = solve(@coa.filter.kalmanBucySplitStep, 0.2);
            [x2, P2] = solve(@coa.filter.kalmanBucySplitStep, 0.1);
            ratio_x = norm(x1 - x_reference) / norm(x2 - x_reference);
            ratio_P = norm(P1 - P_reference) / norm(P2 - P_reference);
            tc.verifyGreaterThan([ratio_x, ratio_P], 3);
            tc.verifyLessThan([ratio_x, ratio_P], 5);
        end

        function eulerMaruyamaIsFirstOrder(tc)
            % eq:kb-euler-maruyama: halving the step halves the error.
            [x_reference, P_reference, solve] = doubleIntegratorConvergence();
            [x1, P1] = solve(@coa.filter.kalmanBucyEulerMaruyama, 0.02);
            [x2, P2] = solve(@coa.filter.kalmanBucyEulerMaruyama, 0.01);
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
            run = @() coa.filter.kalmanBucyEulerMaruyama([0, 1], 1, 1e4, record, ...
                                                         dynamics, model, 0.01);
            tc.verifyError(run, 'coa:filter:kalmanBucy:Diverged');
        end

        function fixedStepRejectsOffGridTimes(tc)
            % Output times must lie on the step grid.
            dynamics = @(~, ~) deal(0, 0, 0.1);
            model = @(x) deal(x, 1, 1);
            record = @(~) deal(0, 0);
            run = @() coa.filter.kalmanBucySplitStep([0, 0.25, 1], 0, 1, record, ...
                                                     dynamics, model, 0.1);
            tc.verifyError(run, 'coa:filter:kalmanBucy:StepGrid');
        end

        function smallPriorSkipsStiffSolver(tc)
            % A prior whose measurement rate is already below switch_rate
            % goes straight to ode45.
            dynamics = @(~, ~) deal(0, 0, 0.1);
            model = @(x) deal(x, 1, 1);
            record = @(~) deal(0, 0);
            [~, ~, info] = coa.filter.kalmanBucyFilter([0, 1], 0, 0.5, record, ...
                                                       dynamics, model, 10);
            tc.verifyEqual(info.switch_time, 0);
            tc.verifyEmpty(info.transient_stats);
            tc.verifyNotEmpty(info.steady_stats);
        end

        function mismatchedSizesError(tc)
            % A covariance that does not match the state is rejected.
            dynamics = @(~, x) deal(x, eye(2), eye(2));
            model = @(x) deal(x, eye(2), eye(2));
            tc.verifyError(@() coa.filter.kalmanBucyRate(0, [1; 2], eye(3), ...
                                                         dynamics, model), ...
                           'coa:filter:kalmanBucy:SizeMismatch');
        end

    end

end

function [n, covariance, dynamics, model, record, x] = randomProblem(seed)
    % A random 4-state problem with two measurements, for rate identities.
    rng(seed, 'twister');
    n = 4;
    A = randn(n);
    covariance = A * A' + eye(n);
    jacobian = randn(n);
    B = randn(n, 2);
    density = B * B';
    measurement_jacobian = randn(2, n);
    noise_density = diag([0.3, 0.7]);
    f = randn(n, 1);
    dynamics = @(~, ~) deal(f, jacobian, density);
    model = @(y) deal(measurement_jacobian * y, measurement_jacobian, noise_density);
    z = randn(2, 1);
    c = randn(2, 1);
    record = @(~) deal(z, c);
    x = randn(n, 1);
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
    [x, covariance] = coa.filter.kalmanBucyFilter(times, x0, initial_covariance, ...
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
    [states, covariances] = method(times, x0, initial_covariance, record, ...
                                   dynamics, model, step);
    x = states(:, end);
    covariance = covariances(:, :, end);
end

function dy = directRhs(time, y, measured_rate, dynamics, model)
    % Non-robust filter for a differentiable record: x-dot = f + K (z-dot - h).
    x = y(1:18);
    P = reshape(y(19:end), 18, 18);
    P = (P + P') / 2;
    [f, P_dot, K] = coa.filter.kalmanBucyRate(time, x, P, dynamics, model);
    [h, ~, ~] = model(x);
    dy = [f + K * (measured_rate(time) - h); P_dot(:)];
end

function [x0, initial_covariance, dynamics, model, scales] = tetherFixture()
    % Tethered three-body system in the classical CR3BP (constant frame),
    % with GNSS-like position measurements of all three bodies.
    scales = struct('length_km', 384400, 'time_s', 375190.258892627);
    mu = 0.012150585609624;
    eta = 0.5;
    halo = [0.831987145310294; 0; 0.12575552414079; 0; 0.239887839725451; 0];
    spin = 2 * pi / (55 * 60) * scales.time_s;
    tether_length = 200 / scales.length_km;
    tether = coa.tether.initialState(halo, tether_length, eta, spin, 0, [1; 0; 0]);
    [positions, velocities] = coa.util.splitState(tether);
    x0 = coa.util.joinState([positions, halo(1:3) + [0; 50; 0] / scales.length_km], ...
                            [velocities, halo(4:6)]);

    frame = struct('separation', 1, 'separation_rate', 0, 'separation_accel', 0);
    reference = struct('length', tether_length, 'rate', 0, 'acceleration', 0, ...
                       'stiffness', spin^2, 'damping', 2 * spin);
    free = @(~, x) coa.orbit.cr3bp(x, mu);
    noise_scale = scales.time_s^3 / (1000 * scales.length_km)^2;
    noise = struct('tension_psd', 5e-7 * noise_scale, ...
                   'transverse_psd', 4e-10 * noise_scale, ...
                   'body_3_acceleration_psd', 3e-6 * noise_scale, ...
                   'common_acceleration_psd', 1.2e-6 * noise_scale);
    dynamics = @(t, x) tetherDynamics(t, x, eta, frame, reference, free, noise);

    % 1 km and 1 m/s per axis; noise_density = (10 m)^2 x 10 s per axis.
    position_var = (1 / scales.length_km)^2;
    velocity_var = (1e-3 / scales.length_km * scales.time_s)^2;
    initial_covariance = blkdiag(position_var * eye(9), velocity_var * eye(9));
    noise_density = (1e-2 / scales.length_km)^2 * (10 / scales.time_s) * eye(9);
    measurement_jacobian = [eye(9), zeros(9)];
    model = @(x) deal(measurement_jacobian * x, measurement_jacobian, noise_density);
end

function [rate, jacobian, density] = tetherDynamics(time, x, eta, frame, ...
                                                    reference, free, noise)
    % Drift, Jacobian and process-noise density of the tethered system.
    [rate, jacobian] = coa.tether.threeBodyRhs(time, x, eta, frame, reference, free);
    density = coa.filter.processNoise(x, eta, noise);
end
