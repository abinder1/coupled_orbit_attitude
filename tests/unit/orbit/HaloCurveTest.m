% Copyright (c) 2026 Andrew Binder

classdef HaloCurveTest < matlab.unittest.TestCase
    % Tests for coa.orbit.haloCurve (eq:hh-halo-curve).
    properties
        state
        period
        mu = 0.012150585609624
        curve
    end

    methods (TestMethodSetup)

        function prepareHalo(tc)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'));
            tc.addTeardown(@path, original_path);
            config = coa.sim.ScenarioConfig();
            [tc.state, tc.period] = ...
                coa.orbit.correctHalo(config.halo_state, 2.78261469, tc.mu);
            tc.curve = coa.orbit.haloCurve(tc.state, tc.period, tc.mu);
        end

    end

    methods (Test)

        function wrapsUnwrappedAndNegativePhases(tc)
            phase = tc.period * [0, 0.13, 0.51, 0.97];
            [h, first, second] = tc.curve.evaluate(phase);
            [shifted, shifted_first, shifted_second] = ...
                tc.curve.evaluate(phase + 3 * tc.period);
            negative = tc.curve.evaluate(phase - 2 * tc.period);
            tc.verifyEqual(shifted, h, 'AbsTol', 1e-11);
            tc.verifyEqual(negative, h, 'AbsTol', 1e-11);
            tc.verifyEqual(shifted_first, first, 'AbsTol', 1e-11);
            tc.verifyEqual(shifted_second, second, 'AbsTol', 1e-11);
        end

        function derivativesMatchCentralDifferences(tc)
            phase = tc.period * [0.13, 0.51, 0.97];
            step = 1e-5;
            [~, first, second] = tc.curve.evaluate(phase);
            [plus, plus_first] = tc.curve.evaluate(phase + step);
            [minus, minus_first] = tc.curve.evaluate(phase - step);
            tc.verifyEqual(first, (plus - minus) / (2 * step), 'AbsTol', 1e-8);
            tc.verifyEqual(second, (plus_first - minus_first) / (2 * step), ...
                           'AbsTol', 1e-8);
        end

        function derivativeAcrossSeamsHasRelaxedTolerance(tc)
            spacing = tc.period / 256;
            phases = [0, 30.5 * spacing];
            step = 1e-5;
            [~, first] = tc.curve.evaluate(phases);
            plus = tc.curve.evaluate(phases + step);
            minus = tc.curve.evaluate(phases - step);
            tc.verifyEqual(first, (plus - minus) / (2 * step), 'AbsTol', 1e-6);
        end

        function samplesAndSeamsAgreeWithDirectPropagation(tc)
            rhs = @(~, state) [state(4:6); coa.orbit.cr3bp(state, tc.mu)];
            options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
            solution = ode113(rhs, [0, tc.period], tc.state, options);
            phases = tc.curve.sample_times(1:end - 1);
            expected = deval(solution, phases);
            tc.verifyEqual(tc.curve.sample_states(:, 1:end - 1), expected, ...
                           'AbsTol', 1e-11);
            tc.verifyEqual(tc.curve.evaluate(phases), expected, 'AbsTol', 1e-11);

            spacing = tc.period / 256;
            seam = 30.5 * spacing;
            around = [seam - 1e-9, seam + 1e-9, tc.period - 1e-9, 1e-9];
            direct = deval(solution, around);
            tc.verifyEqual(tc.curve.evaluate(around), direct, 'AbsTol', 1e-11);
        end

        function rejectsNonperiodicHalo(tc)
            make_curve = @() coa.orbit.haloCurve(tc.state, 0.95 * tc.period, tc.mu);
            tc.verifyError(make_curve, ...
                           'coa:orbit:haloCurve:NotPeriodic');
        end

        function closesWithDe440MassRatioAndCustomGrid(tc)
            mu = 4902.800118 / (398600.435507 + 4902.800118);
            config = coa.sim.ScenarioConfig();
            [state, period] = coa.orbit.correctHalo(config.halo_state, 2.78261469, mu);
            curve = coa.orbit.haloCurve(state, period, mu, 'samples', 32);
            tc.verifySize(curve.sample_states, [6, 33]);
            tc.verifyLessThan(norm(curve.sample_states(:, end) - state, Inf), 1e-11);
            tc.verifyEqual(curve.evaluate(curve.sample_times(1:end - 1)), ...
                           curve.sample_states(:, 1:end - 1), 'AbsTol', 1e-11);
        end

        function rejectsClosureAboveRequestedTolerance(tc)
            period = tc.period * (1 + 1e-9);
            rhs = @(~, state) [state(4:6); coa.orbit.cr3bp(state, tc.mu)];
            options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
            [~, states] = ode113(rhs, [0, period], tc.state, options);
            mismatch = norm(states(end, :).' - tc.state, Inf);
            tc.verifyGreaterThan(mismatch, 1e-11);
            tc.verifyLessThan(mismatch, 1e-8);
            tc.verifyError(@() coa.orbit.haloCurve(tc.state, period, tc.mu), ...
                           'coa:orbit:haloCurve:NotPeriodic');
        end

    end
end
