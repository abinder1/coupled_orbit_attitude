% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        FilterOdeOptionsTest < matlab.unittest.TestCase
    % Tests for coa.sim.internal.estimate.filterOdeOptions, the filter's
    % integration tolerances (eq:pf-covariance-propagation)

    properties (Constant)
        % Largest error allowed, in sigmas for the state and relative to the
        % variance in the worst direction for the covariance.
        error_limit = 1e-3
        seed = 7
    end

    properties (TestParameter)
        % ScenarioConfig settings far from the default scenario's.
        settings = testInputs.scenarioSettings()
    end

    methods (Test)

        function covarianceToleranceFollowsTheSigmas(tc)
            % Over a moment without noise the sigmas stay as they are, so each
            % tolerance must be RelTol times its row's and column's sigma.
            import coa.sim.internal.estimate.filterOdeOptions
            % One sigma for each body's position and velocity, equal in its axes.
            sigmas = repelem(10.^linspace(-6, -3, 6)', 3);
            states = testInputs.tetheredStates();
            packed = coa.filter.packStateCovariance(states{1}, diag(sigmas.^2));
            options = filterOdeOptions(packed, 1e-12, 0.3, noNoise());

            % The moment adds at most (1e-12 * 1e3)^2 of a variance; the rest is
            % rounding.
            growth = 1e-14;
            tc.verifyEqual(options.AbsTol(19:end), ...
                           options.RelTol * reshape(sigmas * sigmas', [], 1), ...
                           'RelTol', growth);
        end

        function exactlyKnownStateGetsTheFloor(tc)
            % Zero sigmas would give tolerances of 0, which ode113 rejects.
            import coa.sim.internal.estimate.filterOdeOptions
            states = testInputs.tetheredStates();
            packed = coa.filter.packStateCovariance(states{1}, zeros(18));
            options = filterOdeOptions(packed, 0.01, 0.3, noNoise());
            tc.verifyEqual(options.AbsTol(19:end), options.AbsTol(1)^2 * ones(324, 1));
        end

        function tetherSpreadsWhatStartsOnOneAxis(tc)
            % An error or noise on the tether's axis alone is turned onto the
            % others by the spin and passed to the other end by the tether:
            % their tolerances must allow for that, or ode113 takes endless
            % tiny steps at the start.
            import coa.sim.internal.estimate.filterOdeOptions
            import filterSteps.filterRhs
            [parameters, config] = testInputs.syntheticScenarioInputs();
            config.tether_direction = [1; 0; 0];
            state = coa.sim.makeInitialEstimate(config, parameters);
            along_x = zeros(18);
            along_x(4, 4) = 1e-14;  % body 2's x position, 40 m
            tension_only = noNoise();
            tension_only.tension_psd = config.process_noise.tension_psd;
            cases = {zeros(18), tension_only; along_x, noNoise()};

            for k = 1:size(cases, 1)
                [start, noise] = cases{k, :};
                packed = coa.filter.packStateCovariance(state, start);
                options = filterOdeOptions(packed, config.duration, ...
                                           config.mass_2_fraction, noise);
                config.process_noise = noise;
                rhs = filterRhs(config, parameters);
                solution = coa.util.integrateToEnd(rhs, [0, config.duration], ...
                                                   packed, options);
                % These take under 200 steps; a stuck run takes thousands.
                tc.verifyLessThan(solution.stats.nsteps, 500);
                [~, covariance] = ...
                    coa.filter.unpackStateCovariance(solution.y(:, end));
                tc.verifyGreaterThan(covariance(5, 5), 0);
            end
        end

    end

    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function segmentsMatchATighterReference(tc, settings)
            % Every segment of a filter pass must end where a tighter
            % integration from the same start does, in every scenario. The initial
            % covariance can be singular, so its factor comes from the estimate:
            % rebuilt from P it would carry round-off as large as the variances
            % checked here.
            [config, parameters, pass, start_factor] = runPass(settings, tc.seed);
            bounds = unique([0, config.measurement_times, config.duration]);
            for k = 1:numel(bounds) - 1
                segment = struct('x', bounds([k, k + 1]), 'y', pass.samples(:, :, k));
                if k > 1
                    [~, start] = coa.filter.unpackStateCovariance(segment.y(:, 1));
                    start_factor = chol(start, 'lower');
                end
                [state, factor] = referenceEnd(segment, start_factor, config, ...
                                               parameters);
                [end_state, covariance] = ...
                    coa.filter.unpackStateCovariance(segment.y(:, end));
                % In units of the reference covariance, whose factor is known
                % without the cancellation its small directions suffer in P.
                difference = factor \ (covariance - factor * factor') / factor';
                difference = (difference + difference') / 2;
                tc.verifyLessThan(norm(factor \ (end_state - state)), ...
                                  tc.error_limit, sprintf('state, segment %d', k));
                tc.verifyLessThan(max(abs(eig(difference))), tc.error_limit, ...
                                  sprintf('covariance, segment %d', k));
            end
        end

    end
end

function noise = noNoise()
    % Process noise with every source off.
    noise = struct('tension_psd', 0, 'transverse_psd', 0, ...
                   'body_3_acceleration_psd', 0, 'common_acceleration_psd', 0);
end

function [config, parameters, pass, factor] = runPass(settings, seed)
    % One filter pass of a scenario in the synthetic ephemeris, and the factor
    % of its initial covariance.
    parameters = testInputs.syntheticEphemerisInputs();
    config = coa.sim.ScenarioConfig(settings{:});
    [state, covariance, factor] = coa.sim.makeInitialEstimate(config, parameters);
    scenario = coa.sim.propagateScenario(state, config, parameters);
    stream = RandStream("mt19937ar", "Seed", seed);
    estimate = coa.sim.perturbInitialState(stream, state, factor);
    pass = coa.sim.internal.estimate.filterPass(stream, scenario, estimate, ...
                                                covariance, config, parameters);
end

function [state, factor] = referenceEnd(segment, start_factor, config, parameters)
    % The state at the segment's end and a lower triangular factor of its
    % covariance, from the transition matrix Phi and the noise's own
    % covariance N: P = Phi * P0 * Phi' + N, with P0 = start_factor * start_factor'.
    RELATIVE = 1e-12;
    state = segment.y(1:18, 1);
    span = segment.x([1, end]);

    % Phi's position and velocity blocks differ by the spin rate, and N's
    % entries have the size filterOdeOptions gives without an initial error.
    spin = max(1, abs(config.spin_rate) * config.time_scale);
    transition_scale = kron([1, 1 / spin; spin, 1], ones(9));
    exactly_known = coa.filter.packStateCovariance(state, zeros(18));
    from_zero = coa.sim.internal.estimate.filterOdeOptions( ...
                                                           exactly_known, ...
                                                           diff(span), ...
                                                           config.mass_2_fraction, ...
                                                           config.process_noise);
    noise_scale = from_zero.AbsTol(19:end) / from_zero.RelTol;
    tolerance = RELATIVE * [ones(18, 1); transition_scale(:); noise_scale];
    options = odeset('RelTol', RELATIVE, 'AbsTol', tolerance);

    filter_rhs = filterSteps.filterRhs(config, parameters);
    rhs = @(time, y) referenceRates(time, y, filter_rhs, config, parameters);
    start = [state; reshape(eye(18), [], 1); zeros(18^2, 1)];
    solution = coa.util.integrateToEnd(rhs, span, start, options);
    last = solution.y(:, end);
    state = last(1:18);
    transition = reshape(last(19:342), 18, 18);
    noise = reshape(last(343:end), 18, 18);
    columns = [transition * start_factor, chol((noise + noise') / 2, 'lower')];
    factor = qr(columns', "econ")';
end

function rates = referenceRates(time, y, filter_rhs, config, parameters)
    % Rates of [x; Phi(:); N(:)], from the filter's own model, whose rate
    % filter_rhs gives x and N.
    rates = filter_rhs(time, y([1:18, 343:666]));
    frame = coa.frame.scales(time, parameters);
    free = @(~, x) coa.orbit.pulsatingEarthMoon(x, frame);
    reference = coa.sim.internal.initial.tetherReference(time, config);
    [~, F] = coa.tether.threeBodyRhs(time, y(1:18), config.mass_2_fraction, ...
                                     frame, reference, free);
    transition_rate = F * reshape(y(19:342), 18, 18);
    rates = [rates(1:18); transition_rate(:); rates(19:end)];
end
