% Copyright (c) 2026 Andrew Binder

function result = runDemo(options)
    % RUNDEMO Propagate the spinning tether from a point on the quasi-halo.
    %   result = tetherQuasiHaloSupport.runDemo(options) places the tether
    %   center of mass on the saved DE440 quasi-halo at options.start_et, with
    %   the tether at options.spin_phase_deg from the rotating +x axis,
    %   propagates the coa.sim truth dynamics, and compares the center of mass
    %   with the quasi-halo. It saves result.mat and the figures selected by
    %   options.plot_modes in options.output_folder. The whole run must lie
    %   within the saved quasi-halo; otherwise it stops before loading DE440
    %   and names the allowed start_et range.
    %
    %   result holds the scenario config, the sample times (solver time and
    %   days), pulsating tether-body, center-of-mass and quasi-halo states,
    %   and the center-of-mass deviation in rotating axes [km; km/s].

    % Load the saved quasi-halo; an empty start_et means the retained perigee.
    halo = load(options.halo_path, 'halo').halo;
    start_et = checkedStartEpoch(halo, options);

    % The spin phase sets the initial tether direction (center of mass toward
    % body 1) about +z, measured from the rotating +x axis.
    phase = deg2rad(options.spin_phase_deg);
    config = coa.sim.ScenarioConfig('ephemeris_start_et', start_et, ...
                                    'duration_s', options.duration_days * 86400, ...
                                    'tether_direction', [cos(phase); sin(phase); 0]);

    % DE440 dynamics over the run window, with solver time 0 at start_et.
    fprintf('Loading DE440 for %.2f days from ET %.3f...\n', ...
            options.duration_days, start_et);
    parameters = coa.sim.loadEphemeris(config, options.config_path);

    % Start the center of mass on the quasi-halo, with the payload parked.
    config.halo_state = startOnQuasiHalo(halo, config, parameters);
    initial = parkedPayloadState(config, parameters);

    % Truth: both tether masses under full DE440 gravity, joined by the
    % spring-damper tether.
    fprintf('Propagating the tether truth...\n');
    scenario = coa.sim.propagateScenario(initial, config, parameters);

    % Sample enough points per spin for the plots to resolve it.
    [times, truth] = sampleTruth(scenario, config, options.samples_per_spin);

    % Body 1 has mass fraction 1 - eta and body 2 has eta.
    body_1 = truth(coa.util.bodyRows(1), :);
    body_2 = truth(coa.util.bodyRows(2), :);
    eta = config.mass_2_fraction;
    center = (1 - eta) * body_1 + eta * body_2;

    % The quasi-halo at the same times, from the same DE440 dynamics.
    fprintf('Evaluating the quasi-halo reference...\n');
    reference = coa.sim.quasiHaloReference(halo, times, config, parameters);

    % The deviation and the tether vector are both differences of pulsating
    % states, so the same map converts them.
    to_rotating_km = rotatingDifferenceMap(times, config, parameters);
    result = struct('config', config, 'options', options, ...
                    'start_et', start_et, 'times', times, ...
                    'days', times * config.time_scale / 86400, ...
                    'body_1', body_1, 'body_2', body_2, 'center', center, ...
                    'reference', reference, ...
                    'deviation', to_rotating_km(center - reference), ...
                    'tether', to_rotating_km(body_1 - body_2));

    % Save the result before plotting, so a plotting error loses no run.
    if ~isfolder(options.output_folder)
        mkdir(options.output_folder);
    end
    save(fullfile(options.output_folder, 'result.mat'), 'result', '-v7.3');

    tetherQuasiHaloSupport.plotQuasiHalo(halo, result, options);
    tetherQuasiHaloSupport.plotTetherMotion(halo, result, options);
    tetherQuasiHaloSupport.plotDeviation(halo, result, options);

    fprintf('Final center-of-mass deviation %.3f km, %.4f m/s; saved in %s\n', ...
            vecnorm(result.deviation(1:3, end)), ...
            1000 * vecnorm(result.deviation(4:6, end)), options.output_folder);
end

function start_et = checkedStartEpoch(halo, options)
    % CHECKEDSTARTEPOCH Start epoch, ET TDB s, after checking the run fits the halo.
    % An empty options.start_et means the retained perigee. The whole run
    % must lie on the saved quasi-halo; this is checked before the slow
    % DE440 load and propagation, as the reference is only evaluated after.
    start_et = options.start_et;
    if isempty(start_et)
        start_et = halo.perigee_et_tdb_s;
    end

    first_et = halo.segment_sample_et_tdb_s(1, 1);
    last_et = halo.segment_sample_et_tdb_s(end, end);
    if start_et < first_et || start_et + options.duration_days * 86400 > last_et
        error('tetherQuasiHaloSupport:runDemo:OutsideQuasiHalo', ...
              ['The run must lie within the saved quasi-halo: start_et in ' ...
               '[%.3f, %.3f] for a %.2f-day run.'], first_et, ...
              last_et - options.duration_days * 86400, options.duration_days);
    end
end

function halo_state = startOnQuasiHalo(halo, config, parameters)
    % STARTONQUASIHALO Rotating center-of-mass state on the quasi-halo at time 0.
    % halo_state is [6 x 1], nondimensional rotating frame.
    start = coa.sim.quasiHaloReference(halo, 0, config, parameters);
    frame = coa.frame.scales(0, parameters);
    halo_state = emframe.orbit.pulsatingToRotating(start, frame.separation, ...
                                                   frame.separation_rate);
end

function initial = parkedPayloadState(config, parameters)
    % PARKEDPAYLOADSTATE Pulsating 18-element truth state with the payload parked.
    % The truth dynamics carry a payload as body 3; park it on body 2, as
    % coa.sim.internal.truth.rendezvousState does before the payload is placed.
    rotating = coa.sim.internal.initial.initialTetherState(config, parameters);
    tether = coa.sim.internal.initial.pulsatingTetherState(rotating, parameters);
    [positions, velocities] = coa.util.splitState(tether);
    initial = coa.util.joinState([positions, positions(:, 2)], ...
                                 [velocities, velocities(:, 2)]);
end

function [times, truth] = sampleTruth(scenario, config, samples_per_spin)
    % SAMPLETRUTH Truth states at samples_per_spin points per inertial spin.
    % Enough samples for plots to resolve the spin; spin_rate is in rad/s and
    % the period in solver time. times is [1 x count] solver time; truth is
    % [18 x count] pulsating states.
    spin_period = 2 * pi / (config.spin_rate * config.time_scale);
    sample_count = ceil(config.duration / spin_period * samples_per_spin) + 1;
    times = linspace(0, config.duration, sample_count);
    truth = deval(scenario.truth_solution, times);
end

function to_rotating_km = rotatingDifferenceMap(times, config, parameters)
    % ROTATINGDIFFERENCEMAP Map pulsating state differences to rotating km, km/s.
    % to_rotating_km(delta) takes [6 x count] differences at times
    % [1 x count] solver time. The pulsating map is linear at each epoch, so
    % differences convert directly: r = s rho and dr/dt = s_dot rho + s v
    % (emframe.orbit); then solver units to km and km/s.
    sample_count = numel(times);
    separation = zeros(1, sample_count);
    separation_rate = zeros(1, sample_count);
    for k = 1:sample_count
        frame = coa.frame.scales(times(k), parameters);
        separation(k) = frame.separation;
        separation_rate(k) = frame.separation_rate;
    end

    unit = [config.length_scale * ones(3, 1); ...
            config.length_scale / config.time_scale * ones(3, 1)];
    to_rotating_km = @(delta) unit .* [separation .* delta(1:3, :); ...
                                       separation_rate .* delta(1:3, :) + ...
                                       separation .* delta(4:6, :)];
end
