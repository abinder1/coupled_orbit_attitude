% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        FilterPassTest < matlab.unittest.TestCase
    % Tests for coa.sim.internal.estimate.filterPass: the tether's curvature
    % after a long coast (eq:pf-curvature-split)

    properties (Constant)
        % Two fixed seeds; the confidence below lets nearly any seed pass.
        seeds = [1, 2]
        run_count = 40
        confidence = 0.999
        % Compiled code may order a sum differently from MATLAB. An update adds
        % and subtracts terms the size of the prior covariance in a solve and a
        % few 18x18 products, so entries differ by this much of
        % sigma(i) * sigma(j) at most.
        rounding = 1000 * eps
    end

    methods (Test)

        function everyPredictionHasTheCurvatureTerm(tc)
            % The covariance an update starts from, and the one at the end of the
            % scenario, must be the propagated one plus its curvature term.
            import coa.sim.internal.estimate.filterPass
            import filterSteps.measurementUpdate
            [config, parameters, truth, uncertainty] = longCoastInputs();
            scenario = coa.sim.propagateScenario(truth, config, parameters);
            % Range rates alone leave the tether's direction uncertain.
            config.measurement_sensors = "dsn_range_rate";
            stream = RandStream("mt19937ar", "Seed", tc.seeds(1));
            pass = filterPass(stream, scenario, truth, uncertainty.covariance, ...
                              config, parameters);

            % Replaying the stream repeats the update's measurement noise.
            reset(stream);
            speed_scale = config.length_scale / config.time_scale;
            sensing = struct('covariances', ...
                             coa.meas.covariances(config.length_scale, speed_scale), ...
                             'angle_rows', zeros(0, 1));
            prior = widened(pass.samples(:, end, 1), config.mass_2_fraction);
            update = pass.updates(1);
            expected = measurementUpdate(stream, prior, update.truth_state, sensing, ...
                                         config, parameters, config.measurement_times);
            prior_scale = sigmaProducts(prior);
            tc.verifyEqual(update.posterior_covariance ./ prior_scale, ...
                           expected.posterior_covariance ./ prior_scale, ...
                           'AbsTol', tc.rounding);
            tc.verifyGreaterThan(curvatureSize(pass.samples(:, end, 1), prior), ...
                                 1e3 * tc.rounding);

            coasted = widened(pass.samples(:, end, end), config.mass_2_fraction);
            [state, covariance] = coa.filter.unpackStateCovariance(coasted);
            [final_state, final_covariance] = ...
                coa.filter.unpackStateCovariance(pass.final_packed);
            scale = sigmaProducts(coasted);
            tc.verifyEqual(final_state, state);
            tc.verifyEqual(final_covariance ./ scale, covariance ./ scale, ...
                           'AbsTol', tc.rounding);
            tc.verifyGreaterThan(curvatureSize(pass.samples(:, end, end), coasted), ...
                                 1e3 * tc.rounding);
        end

    end

    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function firstUpdateAfterALongCoastIsConsistent(tc)
            % An update that starts from a long coast's uncertainty, the tether's length
            % known to metres and its direction to 0.6 degrees, must have a whole-state
            % ANEES inside its bounds. The estimates lie on the exact arc.
            import coa.sim.internal.estimate.filterPass
            [config, parameters, truth, uncertainty] = longCoastInputs();
            scenario = coa.sim.propagateScenario(truth, config, parameters);
            [lower, upper] = coa.filter.meanChiSquareBounds(tc.run_count, 18, ...
                                                            tc.confidence);
            for seed = tc.seeds
                stream = RandStream("mt19937ar", "Seed", seed);
                nees = zeros(tc.run_count, 1);
                for run = 1:tc.run_count
                    estimate = curvedSample(stream, truth, uncertainty);
                    pass = filterPass(stream, scenario, estimate, ...
                                      uncertainty.covariance, config, parameters);
                    update = pass.updates(1);
                    state_error = update.truth_state - update.posterior_state;
                    nees(run) = state_error' * (update.posterior_covariance \ ...
                                                state_error);
                end

                tc.verifyGreaterThan(mean(nees), lower);
                tc.verifyLessThan(mean(nees), upper);
            end
        end

    end
end

function [config, parameters, truth, uncertainty] = longCoastInputs()
    % One update a moment after the start, from the uncertainty a coast of
    % several hours leaves, so no test pays for the coast. uncertainty has
    % fields covariance (18x18), relative (6x1, the true relative state),
    % relative_factor (6x6, errors for tetherErrors.turnedTether), to_bodies
    % (18x6) and other_factor (18x18, center of mass and payload errors).
    [parameters, config] = testInputs.syntheticScenarioInputs();
    config.ekf_iterations = 20;
    config.duration_s = 1;
    config.measurement_times = 0.5 / config.time_scale;

    % The default errors, without those of the relative state.
    config.initial_sigma.relative_position = 0;
    config.initial_sigma.relative_velocity = 0;
    [truth, ~, other_factor] = coa.sim.makeInitialEstimate(config, parameters);
    % The payload meets body 2 at the end, a second away, where the sensors
    % between them are singular: move it off.
    PAYLOAD_OFFSET_KM = 5000;
    payload_rows = coa.util.positionRows(3);
    truth(payload_rows) = truth(payload_rows) + ...
                          PAYLOAD_OFFSET_KM / config.length_scale * [1; 1; 1] / sqrt(3);

    % One-sigma errors: length 1.7 m, turns 0.6 and 0.02 degrees, length rate
    % 0.01 m/s, and direction rates of 0.1 m/s at the 200 km end.
    metre = 1e-3 / config.length_scale;
    metre_per_second = metre * config.time_scale;
    turn_rate = 0.1 * metre_per_second * config.length_scale / config.tether_length_km;
    sigmas = [1.7 * metre, deg2rad(0.6), deg2rad(0.02), ...
              0.01 * metre_per_second, turn_rate, turn_rate];

    [to_relative, to_bodies] = tetherErrors.relativeMaps(config.mass_2_fraction);
    relative = to_relative * truth;
    exact = @(errors) tetherErrors.turnedTether(relative, errors);
    % Truncation is about STEP^2, far under the smallest relative error here.
    STEP = 1e-6;
    jacobian = centralDifferenceJacobian(exact, zeros(6, 1), "step", STEP);
    linear_factor = to_bodies * jacobian * diag(sigmas);
    uncertainty.covariance = other_factor * other_factor' + ...
                             linear_factor * linear_factor';
    uncertainty.relative_factor = diag(sigmas);
    uncertainty.to_bodies = to_bodies;
    uncertainty.relative = relative;
    uncertainty.other_factor = other_factor;
end

function products = sigmaProducts(packed)
    % The 18x18 sigma(i) * sigma(j) of a packed state and covariance.
    [~, covariance] = coa.filter.unpackStateCovariance(packed);
    sigmas = sqrt(diag(covariance));
    products = sigmas * sigmas';
end

function largest = curvatureSize(before, after)
    % The largest entry the curvature term added, in sigma(i) * sigma(j).
    [~, narrow] = coa.filter.unpackStateCovariance(before);
    [~, wide] = coa.filter.unpackStateCovariance(after);
    largest = max(abs(wide - narrow) ./ sigmaProducts(after), [], 'all');
end

function packed = widened(packed, eta)
    % A propagated [x; P(:)] with the curvature term added to P.
    [state, covariance] = coa.filter.unpackStateCovariance(packed);
    covariance = covariance + ...
                 coa.filter.tetherCurvatureCovariance(state, covariance, eta);
    packed = coa.filter.packStateCovariance(state, covariance);
end

function state = curvedSample(stream, truth, uncertainty)
    % An estimate whose relative state is off in tether coordinates.
    errors = uncertainty.relative_factor * randn(stream, 6, 1);
    relative_error = tetherErrors.turnedTether(uncertainty.relative, errors) - ...
                     uncertainty.relative;
    state = truth + uncertainty.to_bodies * relative_error + ...
            uncertainty.other_factor * randn(stream, 18, 1);
end
