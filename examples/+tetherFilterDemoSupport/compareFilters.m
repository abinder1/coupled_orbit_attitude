% Copyright (c) 2026 Andrew Binder

function comparison = compareFilters(config, seed)
    % COMPAREFILTERS Run paired ephemeris-frame and matched-CR3BP comparisons.
    % The ephemeris-anchored initial state is shared in physical coordinates.
    import tetherFilterDemoSupport.*
    validateattributes(seed, {'double'}, {'scalar', 'integer', 'nonnegative'});
    if config.truth_model ~= "ephemeris"
        error('tetherFilterDemoSupport:compareFilters:TruthModel', ...
              'The comparison requires an ephemeris configuration.');
    end
    config.ephemeris_frame = "pulsating";
    config.process_noise = PulsatingScenario.calibratedProcessNoise(config);
    force = config.ephemeris_parameters.force;
    config.mu = force.moonGm / (force.earthGm + force.moonGm);
    [initial, covariance, factor] = Scenario.makeInitialEstimate(config);
    J = Coordinates.reportingJacobian(0, config);
    fixed_state = J * initial;
    fixed_covariance = J * covariance * J';
    fixed_factor = J * factor;

    moon = config.ephemeris_parameters.ephemeris.moon(0);
    [~, frame_rate] = emframe.orbit.earthMoonFrameKinematics(moon);
    delta = frame_rate - [0; 0; 1];
    cross_matrix = [0, -delta(3), delta(2); ...
                    delta(3), 0, -delta(1); ...
                    -delta(2), delta(1), 0];
    initial_map = [eye(9), zeros(9); kron(eye(3), cross_matrix), eye(9)];

    saved_rng = rng;
    cleanup = onCleanup(@() rng(saved_rng));
    labels = ["Ephemeris truth / pulsating filter", ...
              "Ephemeris truth / fixed-scale filter", ...
              "CR3BP truth / CR3BP filter"];
    for k = 1:numel(labels)
        case_config = config;
        if k == 1
            state = initial;
            P = covariance;
            sample_factor = factor;
        else
            case_config.ephemeris_frame = "fixed";
            state = fixed_state;
            P = fixed_covariance;
            sample_factor = fixed_factor;
            if k == 3
                case_config.truth_model = "cr3bp";
                state = initial_map * state;
                P = initial_map * P * initial_map';
                sample_factor = initial_map * sample_factor;
            end
        end
        fprintf('\n%s\n', labels(k));
        rng(seed, 'twister');
        scenario = Scenario.propagateScenario(state, case_config);
        sampled = Scenario.perturbInitialState(state, sample_factor);
        reference = Filter.runFilter(scenario, sampled, P, case_config);
        result = MonteCarlo.runMonteCarlo(scenario, state, P, sample_factor, ...
                                          reference, case_config);
        comparison.cases(k).label = labels(k);
        comparison.cases(k).initial_state = state;
        comparison.cases(k).initial_covariance = P;
        comparison.cases(k).initial_factor = sample_factor;
        comparison.cases(k).result = result;
        if k == 2
            times = linspace(0, config.duration, ceil(config.duration_s / 30) + 1);
            truth = deval(scenario.truth_solution, times);
            comparison.acceleration = compareAccelerations(case_config, times, truth);
        end
    end
    comparison.seed = seed;
    comparison.duration_s = config.duration_s;
    comparison.process_noise = config.process_noise;
    comparison.initial_frame_rate = frame_rate;
    clear cleanup;
end
