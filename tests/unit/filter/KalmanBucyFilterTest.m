% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        KalmanBucyFilterTest < matlab.unittest.TestCase
    % Tests for coa.filter.kalmanBucy.runFilter (eq:kb-robust, eq:kb-algebraic).
    % Each check compares against a result derived independently of the method:
    % closed-form Riccati solutions, the exact information-form solution and
    % direct ode15s integration of the non-robust filter equations.
    properties (TestParameter)
        % Every transient form with a stiff and a nonstiff solver, but for
        % the Hamiltonian form with a stiff one, which runFilter refuses.
        transient = struct('covariance_ode15s', {{"covariance", @ode15s}}, ...
                           'covariance_ode45', {{"covariance", @ode45}}, ...
                           'information_ode15s', {{"information", @ode15s}}, ...
                           'information_ode45', {{"information", @ode45}}, ...
                           'square_root_ode15s', {{"square_root", @ode15s}}, ...
                           'square_root_ode45', {{"square_root", @ode45}}, ...
                           'hamiltonian_ode45', {{"hamiltonian", @ode45}})

        % Implicit solvers, bare and wrapped in an anonymous function.
        implicit_solver = struct('ode15s', @ode15s, 'ode23s', @ode23s, ...
                                 'ode23t', @ode23t, 'ode23tb', @ode23tb, ...
                                 'wrapped', @(varargin) ode15s(varargin{:}))
    end

    methods (Test)

        function rejectsTimesThatDoNotIncrease(tc)
            % Repeated output times would leave a segment of zero length.
            record = @(~) deal(0, 0);
            dynamics = @(~, ~) deal(0, 0, 1);
            model = @(x) deal(x, 1, 1);
            run = @() coa.filter.kalmanBucy.runFilter([0, 1, 1], 0, 1, record, ...
                                                      dynamics, model, 1);
            tc.verifyError(run, 'coa:filter:kalmanBucy:Times');
        end

        function refusesImplicitSolverInHamiltonianTransient(tc, implicit_solver)
            % The pairing steps over the gain-collapse pulse (eq:kb-gain-pulse).
            record = @(~) deal(0, 0);
            dynamics = @(~, ~) deal(0, 0, 1);
            model = @(x) deal(x, 1, 1);
            run = @() coa.filter.kalmanBucy.runFilter([0, 1], 0, 1, record, ...
                                                      dynamics, model, 1, ...
                                                      'transient_form', ...
                                                      "hamiltonian", ...
                                                      'transient_solver', ...
                                                      implicit_solver);
            tc.verifyError(run, 'coa:filter:kalmanBucy:ImplicitHamiltonian');
        end

        function implicitSolverRunsHamiltonianSteadyPhase(tc)
            % From a prior that skips the transient, the steady phase may pair
            % the two. Without dynamics or process noise the exact answer is
            % P = 1 / (1 / p0 + t / r), x = P (x0 / p0 + z(t) / r); the estimate
            % is checked too, as it is what the pairing gets wrong in a transient.
            r = 0.05;
            p0 = 0.2;
            x0 = 1;
            dynamics = @(~, ~) deal(0, 0, 0);
            model = @(x) deal(x, 1, r);
            path = @(t) 2 * t + 0.1 * sin(9 * t);
            record = @(t) deal(path(t), 0);
            times = linspace(0, 1, 11);
            run_filter = @coa.filter.kalmanBucy.runFilter;
            [x, P, info] = run_filter(times, x0, p0, record, dynamics, model, 10, ...
                                      'steady_form', "hamiltonian", ...
                                      'steady_solver', @ode15s);

            % The solver's local RelTol is 1e-10; 1e-7 leaves room for the error
            % it accumulates over the run.
            expected_P = 1 ./ (1 / p0 + times / r);
            tc.verifyEqual(squeeze(P)', expected_P, 'RelTol', 1e-7);
            tc.verifyEqual(x, expected_P .* (x0 / p0 + path(times) / r), ...
                           'AbsTol', 1e-7);
            tc.verifyEmpty(info.transient_stats);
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
            run_filter = @coa.filter.kalmanBucy.runFilter;
            [~, P, info] = run_filter(times, 1, p0, record, ...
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

            run_filter = @coa.filter.kalmanBucy.runFilter;
            [x, P] = run_filter(times, x0, P0, record, ...
                                dynamics, ...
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

            [~, P] = coa.filter.kalmanBucy.runFilter([0, 200], [0; 0], ...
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
            [x, P, info] = coa.filter.kalmanBucy.runFilter(times, x0, P0, record, ...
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

        function smallPriorSkipsStiffSolver(tc)
            % A prior whose measurement rate is already below switch_rate
            % goes straight to ode45.
            dynamics = @(~, ~) deal(0, 0, 0.1);
            model = @(x) deal(x, 1, 1);
            record = @(~) deal(0, 0);
            [~, ~, info] = coa.filter.kalmanBucy.runFilter([0, 1], 0, 0.5, record, ...
                                                           dynamics, model, 10);
            tc.verifyEqual(info.switch_time, 0);
            tc.verifyEmpty(info.transient_stats);
            tc.verifyNotEmpty(info.steady_stats);
        end

    end

end

function dy = directRhs(time, y, measured_rate, dynamics, model)
    % Non-robust filter for a differentiable record: x-dot = f + K (z-dot - h).
    x = y(1:18);
    P = reshape(y(19:end), 18, 18);
    P = (P + P') / 2;
    [f, P_dot, K] = coa.filter.kalmanBucy.rate(time, x, P, dynamics, model);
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
    start = struct('length', tether_length, 'length_rate', 0, ...
                   'spin_rate', spin, 'direction', [1; 0; 0]);
    tether = coa.tether.initialState(halo, eta, start);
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
    system = struct('eta', eta, 'frame', frame, 'reference', reference, ...
                    'free', free, 'noise', noise);
    dynamics = @(t, x) tetherDynamics(t, x, system);

    % 1 km and 1 m/s per axis; noise_density = (10 m)^2 x 10 s per axis.
    position_var = (1 / scales.length_km)^2;
    velocity_var = (1e-3 / scales.length_km * scales.time_s)^2;
    initial_covariance = blkdiag(position_var * eye(9), velocity_var * eye(9));
    noise_density = (1e-2 / scales.length_km)^2 * (10 / scales.time_s) * eye(9);
    measurement_jacobian = [eye(9), zeros(9)];
    model = @(x) deal(measurement_jacobian * x, measurement_jacobian, noise_density);
end

function [rate, jacobian, density] = tetherDynamics(time, x, system)
    % Drift, Jacobian and process-noise density of the tethered system.
    [rate, jacobian] = coa.tether.threeBodyRhs(time, x, system.eta, system.frame, ...
                                               system.reference, system.free);
    density = coa.filter.processNoise(x, system.eta, system.noise);
end
