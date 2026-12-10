% Copyright (c) 2026 Andrew Binder

classdef PhaseFreeEuclideanTest < matlab.unittest.TestCase
    % Tests for the phase-free solver core on the real DE440 setup
    % (eq:pfe-cost, eq:pfe-gradient, eq:pfe-hessian, eq:pfe-epsilon,
    % eq:pff-gradient, eq:pff-hessian, eq:pff-epsilon, eq:pfe-start).
    % Central differences of the discretized cost check the evaluator
    % against itself, with a tight ODE tolerance and a half-revolution run.
    % Needs DE440 (experiments/tether_filter/ephemeris-truth-config.json).

    properties
        setup
        start_states
        states
        phase
        epsilon = 0.3
    end

    methods (TestClassSetup)

        function buildProblem(tc)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'), ...
                    fullfile(root, 'external', 'ephem_integrator', 'toolbox'), ...
                    fullfile(root, 'experiments', 'phase_free_homotopy'));
            tc.addTeardown(@path, original_path);
            options = phaseFreeSupport.defaultOptions();
            options.revolutions = 0.5;
            options.segments_per_revolution = 4;
            options.phase_degree = 3;
            options.quadrature_nodes = 20;
            options.ode = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
            tc.setup = phaseFreeSupport.buildSetup(options);
            rng(11);
            tc.start_states = tc.setup.start_states;
            tc.states = tc.start_states + ...
                              1e-4 * randn(size(tc.start_states));
            tc.phase = 1e-3 * randn(size(tc.setup.start_phase));
        end

    end

    methods (Test)

        function startIsRoot(tc)
            % eq:pfe-start: L x = h(theta_0 + lambda) solves the eps = 0 dynamics.
            s = tc.setup;
            r = phaseFreeSupport.evaluateCost(s, s.start_states, s.start_phase, 0);
            tc.verifyLessThan(r.J, 1e-18);
            tc.verifyLessThan(norm(r.c, Inf), 1e-9);
            tc.verifyLessThan(norm(r.gx, Inf), 1e-9);
            tc.verifyLessThan(s.fit_check.state_error, 1e-10);
            tc.verifyLessThan(s.fit_check.field_error, 1e-8);
        end

        function gradientMatchesCost(tc)
            tc.checkGradient(tc.setup.metric_fn);
        end

        function gradientWithPhaseMetric(tc)
            tc.checkGradient(tc.phaseMetric());
        end

        function phaseBlocksMatchGradient(tc)
            tc.checkPhaseBlocks(tc.setup.metric_fn);
        end

        function phaseBlocksWithPhaseMetric(tc)
            tc.checkPhaseBlocks(tc.phaseMetric());
        end

        function gaussNewtonExactAtStart(tc)
            % Hxx and d_eps grad_x J are exact where S = 0 (eq:pfe-hessian).
            s = tc.setup;
            x = s.start_states;
            d = s.start_phase;
            r = phaseFreeSupport.evaluateCost(s, x, d, 0);
            h = 1e-5;
            Hxx = zeros(numel(x));
            for k = 1:numel(x)
                dx = zeros(size(x));
                dx(k) = h;
                Hxx(:, k) = (tc.cost(x + dx, d, 0).gx - ...
                             tc.cost(x - dx, d, 0).gx) / (2 * h);
            end
            tc.verifyLessThan(relative(r.Hxx, Hxx), 1e-5);
            plus = tc.cost(x, d, h);
            minus = tc.cost(x, d, -h);
            tc.verifyLessThan(relative(r.gex, (plus.gx - minus.gx) / (2 * h)), 1e-5);
            tc.verifyLessThan(relative(r.ged, (plus.gd - minus.gd) / (2 * h)), 1e-5);
        end

        function epsilonPhaseDerivativeExact(tc)
            % d_eps dJ/dd is exact away from S = 0 (eq:pff-epsilon).
            for metric = {tc.setup.metric_fn, tc.phaseMetric()}
                x = tc.states;
                d = tc.phase;
                e = tc.epsilon;
                r = tc.cost(x, d, e, metric{1});
                h = 1e-5;
                plus = tc.cost(x, d, e + h, metric{1});
                minus = tc.cost(x, d, e - h, metric{1});
                tc.verifyLessThan(relative(r.ged, ...
                                           (plus.gd - minus.gd) / (2 * h)), 1e-5);
            end
        end

        function constraintDerivatives(tc)
            % Dc and dc/deps of eq:pfe-constraints.
            x = tc.states;
            d = tc.phase;
            e = tc.epsilon;
            r = tc.cost(x, d, e);
            h = 1e-6;
            Dc = zeros(size(r.Dc));
            for k = 1:numel(x)
                dx = zeros(size(x));
                dx(k) = h;
                Dc(:, k) = (tc.cost(x + dx, d, e).c - ...
                            tc.cost(x - dx, d, e).c) / (2 * h);
            end
            tc.verifyLessThan(relative(full(r.Dc), Dc), 1e-6);
            fd = (tc.cost(x, d, e + h).c - tc.cost(x, d, e - h).c) / (2 * h);
            tc.verifyLessThan(relative(r.dc_deps, fd), 1e-6);
        end

        function kktStartPinsAndShape(tc)
            % KKT layout and start pins (eq:pfe-kkt, eq:pff-mode-pins).
            s = tc.setup;
            pins = [1, 0, 0, 0, 0, 0; 0, 0, 0, 0, 1, 0];
            problem = struct('setup', s, 'metric_fn', s.metric_fn, ...
                             'm_sigma', s.m_sigma, 'start_pins', pins, ...
                             'hdd_mode', 'exact');
            nm = 6 * (s.n - 1) + 2;
            z = [tc.states; tc.phase; zeros(nm, 1)];
            [residual, jacobian, partial] = ...
                phaseFreeSupport.kktSystem(z, tc.epsilon, problem);
            tc.verifyEqual(size(jacobian), numel(z) * [1, 1]);
            tc.verifySize(residual, size(z));
            tc.verifyEqual(partial(end - 1:end), [0; 0]);
            rate = s.mesh_rate(1);
            scaled = tc.states(1:6) .* [1; 1; 1; 1 / rate * [1; 1; 1]];
            expected = pins * (scaled - phaseFreeSupport.fourierEval(s.fit, s.theta0));
            tc.verifyEqual(residual(end - 1:end), expected, 'AbsTol', 1e-14);
            % Multiplier columns of the stationarity rows are the transposed
            % constraint Jacobian.
            nv = 6 * s.n + s.n * s.q;
            tc.verifyEqual(full(jacobian(1:nv, nv + 1:end)), ...
                           full(jacobian(nv + 1:end, 1:nv))', 'AbsTol', 1e-15);
        end

    end

    methods

        function r = cost(tc, x, d, e, metric_fn)
            if nargin < 5
                metric_fn = tc.setup.metric_fn;
            end
            r = phaseFreeSupport.evaluateCost(tc.setup, x, d, e, ...
                                              'metric_fn', metric_fn);
        end

        function metric_fn = phaseMetric(tc)
            % A smooth phase-dependent metric to exercise W_p and W_pp.
            period = tc.setup.period;
            metric_fn = @(theta) syntheticMetric(theta, period);
        end

        function checkGradient(tc, metric_fn)
            % eq:pff-gradient against central differences of J.
            x = tc.states;
            d = tc.phase;
            e = tc.epsilon;
            r = tc.cost(x, d, e, metric_fn);
            h = 1e-6;
            gx = zeros(size(x));
            for k = 1:numel(x)
                dx = zeros(size(x));
                dx(k) = h;
                gx(k) = (tc.cost(x + dx, d, e, metric_fn).J - ...
                         tc.cost(x - dx, d, e, metric_fn).J) / (2 * h);
            end
            gd = zeros(size(d));
            for k = 1:numel(d)
                dd = zeros(size(d));
                dd(k) = h;
                gd(k) = (tc.cost(x, d + dd, e, metric_fn).J - ...
                         tc.cost(x, d - dd, e, metric_fn).J) / (2 * h);
            end
            ge = (tc.cost(x, d, e + h, metric_fn).J - ...
                  tc.cost(x, d, e - h, metric_fn).J) / (2 * h);
            tc.verifyLessThan(relative(r.gx, gx), 1e-5);
            tc.verifyLessThan(relative(r.gd, gd), 1e-5);
            tc.verifyLessThan(relative(r.ge, ge), 1e-5);
        end

        function checkPhaseBlocks(tc, metric_fn)
            % Exact H_dd and H_xd (eq:pff-hessian) against differences of
            % the gradient; the Gauss-Newton H_dd differs away from S = 0.
            x = tc.states;
            d = tc.phase;
            e = tc.epsilon;
            r = tc.cost(x, d, e, metric_fn);
            h = 1e-5;
            Hdd = zeros(numel(d));
            Hxd = zeros(numel(x), numel(d));
            for k = 1:numel(d)
                dd = zeros(size(d));
                dd(k) = h;
                plus = tc.cost(x, d + dd, e, metric_fn);
                minus = tc.cost(x, d - dd, e, metric_fn);
                Hdd(:, k) = (plus.gd - minus.gd) / (2 * h);
                Hxd(:, k) = (plus.gx - minus.gx) / (2 * h);
            end
            tc.verifyLessThan(relative(r.Hdd, Hdd), 1e-6);
            tc.verifyLessThan(relative(r.Hxd, Hxd), 1e-6);
            tc.verifyGreaterThan(relative(r.Hdd_gn, Hdd), 1e-8);
        end

    end
end

function error_value = relative(a, b)
    error_value = max(abs(a(:) - b(:))) / max(max(abs(b(:))), eps);
end

function [weight, weight_p, weight_pp] = syntheticMetric(theta, period)
    omega = 2 * pi / period;
    offsets = (0:5)';
    diagonal = 1 + 0.3 * sin(omega * theta + offsets);
    weight = diag(diagonal);
    weight_p = diag(0.3 * omega * cos(omega * theta + offsets));
    weight_pp = diag(-0.3 * omega^2 * sin(omega * theta + offsets));
    mixing = [1, 0.2; 0.2, 1];
    weight(1:2, 1:2) = weight(1:2, 1:2) + 0.1 * mixing * cos(omega * theta);
    weight_p(1:2, 1:2) = weight_p(1:2, 1:2) - 0.1 * omega * mixing * sin(omega * theta);
    weight_pp(1:2, 1:2) = weight_pp(1:2, 1:2) - ...
                          0.1 * omega^2 * mixing * cos(omega * theta);
end
