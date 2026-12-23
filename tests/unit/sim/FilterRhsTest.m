% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        FilterRhsTest < matlab.unittest.TestCase
    % Tests for coa.sim.internal.estimate.filterRhs (eq:pf-spin-conservation,
    % eq:pf-covariance-propagation)

    properties (Constant)
        % Any random state must pass; the seed is fixed only so a failure repeats.
        seed = 5
        state_count = 5
        % Far above the few eps the two orders of summation can differ by.
        rounding = 1e-12
        non_finite = 'coa:sim:internal:filterRhs:NonFinite'
    end

    properties (TestParameter)
        % ScenarioConfig settings far from the default scenario's.
        settings = testInputs.scenarioSettings()
        % What must never enter the integration.
        bad_value = struct('NaN', NaN, 'Inf', Inf)
    end

    methods (Test)

        function matchesTheCheckedFunctions(tc, settings)
            % The rate must be the one coa.filter.stateCovarianceRhs gives with
            % coa.orbit.pulsatingEarthMoon, at random states and times. Both share
            % their math, which the tests of the public functions check; this checks
            % the settings, frame terms and body order filterRhs feeds it.
            parameters = testInputs.syntheticEphemerisInputs();
            config = coa.sim.ScenarioConfig(settings{:});
            rhs = coa.sim.internal.estimate.filterRhs(config, parameters);
            nominal = coa.sim.makeInitialEstimate(config, parameters);
            stream = RandStream("mt19937ar", "Seed", tc.seed);
            for k = 1:tc.state_count
                time = config.duration * rand(stream);
                % A tenth of the state's size moves and stretches the tether far
                % from its reference, on every axis.
                state = nominal + 0.1 * norm(nominal) * randn(stream, 18, 1);
                spread = randn(stream, 18);
                packed = coa.filter.packStateCovariance(state, spread * spread');
                expected = checkedRates(time, packed, config, parameters);
                actual = rhs(time, packed);
                % Each block by its own size, or the tether's large rates would
                % hide an error in the payload's.
                tether = [coa.util.velocityRows(1), coa.util.velocityRows(2)];
                payload = coa.util.velocityRows(3);
                for rows = {coa.util.positionRows(), tether, payload, 19:342}
                    block = expected(rows{1});
                    tc.verifyEqual(actual(rows{1}), block, ...
                                   'AbsTol', tc.rounding * norm(block, Inf));
                end
            end
        end

        function processNoiseReachesTheCovariance(tc)
            % Real noise is tiny beside the random covariances above, so check it
            % alone, from an exactly known state.
            [parameters, config] = testInputs.syntheticScenarioInputs();
            state = coa.sim.makeInitialEstimate(config, parameters);
            packed = coa.filter.packStateCovariance(state, zeros(18));
            rhs = coa.sim.internal.estimate.filterRhs(config, parameters);
            time = config.duration / 2;
            actual = rhs(time, packed);
            expected = checkedRates(time, packed, config, parameters);
            tc.verifyEqual(actual(19:end), expected(19:end), ...
                           'RelTol', tc.rounding);
            tc.verifyGreaterThan(norm(actual(19:end)), 0);
        end

        function rejectsNonFiniteInputs(tc, bad_value)
            % A bad state or covariance entry must fail at once: an Inf there can
            % leave ode113 taking endless tiny steps.
            [rhs, packed] = shortScenarioRhs();
            for row = [1, 342]
                start = packed;
                start(row) = bad_value;
                tc.verifyError(@() rhs(0, start), tc.non_finite);
            end
        end

        function nanRateStopsTheIntegration(tc)
            % ode113 accepts a NaN rate and would return NaN results; the next
            % call must catch it. (It stops at an Inf by itself.)
            [rhs, packed, duration] = shortScenarioRhs();
            broken = @(time, y) rhs(time, y) + nanAfter(time, duration / 2);
            tc.verifyError(@() coa.util.integrateToEnd(broken, [0, duration], ...
                                                       packed, odeset()), ...
                           tc.non_finite);
        end

        function settingsAreCheckedOnce(tc)
            % Bad noise, and a tether reeled in to nothing before the end, must
            % fail when the rate function is made, before any integration.
            [parameters, config] = testInputs.syntheticScenarioInputs();
            make = @(config) coa.sim.internal.estimate.filterRhs(config, parameters);
            negative = config;
            negative.process_noise.tension_psd = -1;
            tc.verifyError(@() make(negative), ...
                           'MATLAB:processNoise:expectedNonnegative');
            reeled_in = config;
            reeled_in.tether_length_rate = ...
                -2 * config.spring_damper.initial_length / config.duration;
            tc.verifyError(@() make(reeled_in), 'MATLAB:validators:mustBePositive');
        end

        function modeledTetherKeepsItsInertialSpin(tc)
            % Nothing but the weak gravity gradient torques a tether of constant length,
            % so its modeled inertial spin must hold while the Earth-Moon distance
            % changes and the frame tilts (eq:pf-spin-conservation).
            [parameters, config] = testInputs.syntheticScenarioInputs();
            config.duration_s = 4 * coa.util.secondsPerHour();
            [times, spin] = modeledInertialSpin(config, parameters);
            spin_rate = vecnorm(spin);
            axis_angle = acos(min(1, spin(:, 1)' * spin ./ (spin_rate(1) * spin_rate)));

            % In units of the Kepler rate the gravity gradient is a few times 1 and
            % the squared spin 2e5, so it moves the spin rate by about 1e-5 of
            % itself and, over this arc of 0.04, the axis by less than 1e-3 rad.
            rate_tolerance = 5e-5;
            tc.verifyEqual(spin_rate, spin_rate(1) * ones(size(times)), ...
                           'RelTol', rate_tolerance);
            tc.verifyLessThan(max(axis_angle), 1e-3);

            % The Kepler-clock model lets the spin follow the square root of the
            % separation; the separation must change enough to show that.
            first = coa.frame.scales(times(1), parameters);
            last = coa.frame.scales(times(end), parameters);
            tc.verifyGreaterThan(abs(sqrt(last.separation / first.separation) - 1), ...
                                 5 * rate_tolerance);
        end

    end
end

function rate = checkedRates(time, packed, config, parameters)
    % The filter's rate from the public functions, which check every input.
    frame = coa.frame.scales(time, parameters);
    reference = coa.sim.internal.initial.tetherReference(time, config);
    free = @(~, x) coa.orbit.pulsatingEarthMoon(x, frame);
    checked = @coa.filter.stateCovarianceRhs;
    rate = checked(time, packed, config.mass_2_fraction, frame, reference, free, ...
                   config.process_noise);
end

function [rhs, packed, duration] = shortScenarioRhs()
    % The rate function of a short scenario, its exactly known initial state as
    % [x; P(:)], and its length in solver time.
    [parameters, config] = testInputs.syntheticScenarioInputs();
    rhs = coa.sim.internal.estimate.filterRhs(config, parameters);
    state = coa.sim.makeInitialEstimate(config, parameters);
    packed = coa.filter.packStateCovariance(state, zeros(18));
    duration = config.duration;
end

function change = nanAfter(time, start)
    % A 342x1 change of the rate: 0 until start, then NaN in the last row.
    change = zeros(342, 1);
    if time > start
        change(end) = NaN;
    end
end

function [times, spin] = modeledInertialSpin(config, parameters)
    % Propagate the filter's state, without covariance or noise, and return the
    % tether's inertial spin vector [3 x n] (d x d_dot) / |d|^2 at the times.
    config.process_noise = ...
        struct('tension_psd', 0, 'transverse_psd', 0, ...
               'body_3_acceleration_psd', 0, 'common_acceleration_psd', 0);
    rhs = coa.sim.internal.estimate.filterRhs(config, parameters);
    state = coa.sim.makeInitialEstimate(config, parameters);
    solution = coa.util.integrateToEnd(rhs, [0, config.duration], ...
                                       [state; zeros(18^2, 1)], ...
                                       odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
    to_inertial = @emframe.orbit.pulsatingToEmbInertial;
    times = linspace(0, config.duration, 25);
    spin = zeros(3, numel(times));
    for k = 1:numel(times)
        packed = deval(solution, times(k));
        moon = parameters.ephemeris.moon(times(k));
        body_1 = to_inertial(packed(coa.util.bodyRows(1)), moon);
        body_2 = to_inertial(packed(coa.util.bodyRows(2)), moon);
        relative = body_2 - body_1;
        spin(:, k) = cross(relative(1:3), relative(4:6)) / norm(relative(1:3))^2;
    end
end
