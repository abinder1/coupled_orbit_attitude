% Copyright (c) 2026 Andrew Binder

classdef PhaseFreeFloquetTest < matlab.unittest.TestCase
    % Tests the Floquet basis, metric and pins of the phase-free prototype
    % (eq:pff-lambda, eq:pff-basis, eq:pff-dual-flow, eq:pff-metric,
    % eq:pff-metric-derivatives, eq:pff-theta, eq:pff-mode-pins) on the
    % Earth-Moon halo of the test fixtures.

    properties (Constant)
        weights = [3, 2, 0.5, 0.5, 10, 0.2]
    end

    properties
        basis
        mu
        original_path
    end

    methods (TestClassSetup)

        function buildBasis(tc)
            % Put the code on the path and build the basis once (256 samples).
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            tc.original_path = path;
            addpath(fullfile(root, 'toolbox'), ...
                    fullfile(root, 'external', 'ephem_integrator', 'toolbox'), ...
                    fullfile(root, 'experiments', 'phase_free_homotopy'));
            tc.addTeardown(@path, tc.original_path);
            tc.mu = 0.01215058560962404;
            config = coa.sim.ScenarioConfig();
            [state_0, period] = coa.orbit.correctHalo(config.halo_state, ...
                                                      2.78261469, tc.mu);
            tc.basis = phaseFreeSupport.floquetBasis(state_0, period, tc.mu, ...
                                                     'num_samples', 256);
        end

    end

    methods (Test)

        function multipliersHaveHaloStructure(tc)
            % Two unit multipliers, a unit-modulus pair, a reciprocal pair.
            m = tc.basis.multipliers;
            tc.verifyEqual(abs(m(3:4)), [1; 1], 'AbsTol', 1e-8);
            tc.verifyEqual(m(5) * m(6), 1, 'RelTol', 1e-8);
            tc.verifyGreaterThan(m(5), 1);
            tc.verifyGreaterThanOrEqual(tc.basis.beta, 0);
            tc.verifyLessThan(tc.basis.diagnostics.jordan_error, 1e-9);
        end

        function basisIsPeriodic(tc)
            % E(P_K) = E(0) (eq:pff-basis).
            tc.verifyLessThan(tc.basis.diagnostics.periodicity_error, 1e-9);
        end

        function firstColumnIsFlowAndDualMapsItToE1(tc)
            % e_1 = h' and Z h' = e1 off the fit samples (eq:pff-dual-flow).
            d = tc.basis.diagnostics;
            tc.verifyLessThan(d.flow_error, 1e-9);
            tc.verifyLessThan(d.dual_flow_error, 1e-9);
        end

        function dualDecouplesLinearFlow(tc)
            % Z(theta) Phi(theta) y0 = expm(Lambda theta) Z(0) y0.
            tc.verifyLessThan(tc.basis.diagnostics.decoupling_error, 1e-9);
        end

        function fitInvertsBasisOffSamples(tc)
            % The Fourier fit of Z inverts the exact E between samples.
            d = tc.basis.diagnostics;
            tc.verifyLessThan(d.inverse_error, 1e-8);
            tc.verifyLessThan(d.kappa_max, 1e3);
        end

        function metricDerivativesMatchFiniteDifferences(tc)
            % W_F' and W_F'' against differences of W_F (eq:pff-metric-derivatives).
            metric_fn = phaseFreeSupport.floquetMetric(tc.basis, tc.weights);
            step = 1e-5;
            for theta = [0.13, 1.7, 4.9] * tc.basis.period
                [W, W_p, W_pp] = metric_fn(theta);
                [W_plus, W_p_plus] = metric_fn(theta + step);
                [W_minus, W_p_minus] = metric_fn(theta - step);
                tc.verifyEqual(W, W', 'AbsTol', 1e-12 * norm(W));
                tc.verifyEqual(W_p, (W_plus - W_minus) / (2 * step), ...
                               'AbsTol', 1e-6 * norm(W_p));
                tc.verifyEqual(W_pp, (W_p_plus - W_p_minus) / (2 * step), ...
                               'AbsTol', 1e-6 * norm(W_pp));
            end
        end

        function phaseStiffnessIsD1(tc)
            % h'' W_F h' = d1 and h'' W_F S = d1 c1 (eq:pff-theta).
            metric_fn = phaseFreeSupport.floquetMetric(tc.basis, tc.weights);
            theta = 0.37 * tc.basis.period;
            h = deval(tc.basis.stm, theta, 1:6);
            h_p = [h(4:6); coa.orbit.cr3bp(h, tc.mu)];
            W = metric_fn(theta);
            S = 1e-3 * [0.4; -0.2; 0.7; 0.1; -0.5; 0.3];
            z = phaseFreeSupport.fourierEval(tc.basis.zfit, theta);
            Z = reshape(z, 6, 6);
            c = Z * S;
            tc.verifyEqual(h_p' * W * h_p, tc.weights(1), 'RelTol', 1e-9);
            tc.verifyEqual(h_p' * W * S, tc.weights(1) * c(1), 'RelTol', 1e-8);
            tc.verifyEqual(S' * W * S, sum(tc.weights' .* c.^2), 'RelTol', 1e-10);
        end

        function pointwiseMinimizerIsLinearFloquetPhase(tc)
            % With c1 = 0 at theta*, the W_F minimizer moves O(s^2) from it
            % (eq:pff-theta, pointwise limit); the Euclidean one moves O(s).
            weights = [1, 1, 0.1, 0.1, 10, 0.1];
            metric_fn = phaseFreeSupport.floquetMetric(tc.basis, weights);
            period = tc.basis.period;
            halo = @(u) deval(tc.basis.stm, mod(u, period), 1:6);
            theta = 0.37 * period;
            e = phaseFreeSupport.fourierEval(tc.basis.efit, theta);
            y = reshape(e, 6, 6) * [0; 0.8; -0.5; 0.3; 0.6; -0.4];
            settings = optimset('TolX', 1e-15);
            window = theta + 0.01 * period * [-1, 1];
            offsets = zeros(2, 2);
            for k = 1:2
                state = halo(theta) + 10^(-2 - k) * y;
                floquet = fminbnd(@(u) cost(state - halo(u), metric_fn(u)), ...
                                  window(1), window(2), settings);
                euclidean = fminbnd(@(u) cost(state - halo(u), eye(6)), ...
                                    window(1), window(2), settings);
                offsets(k, :) = abs([floquet, euclidean] - theta);
            end
            ratio = offsets(1, :) ./ offsets(2, :);
            tc.verifyGreaterThan(ratio(1), 50);
            tc.verifyLessThan(ratio(2), 20);
            tc.verifyLessThan(offsets(1, 1), 0.05 * offsets(1, 2));
        end

        function pinsAreDualRowsOfZeroWeightModes(tc)
            % Pins annihilate every mode but the zero-weight ones (eq:pff-mode-pins).
            weights = [3, 2, 0, 0, 10, 0];
            theta_0 = 0.21 * tc.basis.period;
            pins = phaseFreeSupport.floquetPins(tc.basis, weights, theta_0);
            E = reshape(phaseFreeSupport.fourierEval(tc.basis.efit, theta_0), ...
                        6, 6);
            identity = eye(6);
            tc.verifyEqual(pins * E, identity([3, 4, 6], :), 'AbsTol', 1e-8);
            none = phaseFreeSupport.floquetPins(tc.basis, tc.weights, 0);
            tc.verifySize(none, [0, 6]);
            tc.verifyError(@() phaseFreeSupport.floquetPins(tc.basis, ...
                                                            [0, 1, 1, 1, 1, 1], 0), ...
                           'phaseFreeSupport:floquetPins:PhaseOrFamily');
        end

    end
end

function value = cost(error, weight)
    value = 0.5 * (error' * weight * error);
end
