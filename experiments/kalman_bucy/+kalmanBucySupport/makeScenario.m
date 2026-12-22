% Copyright (c) 2026 Andrew Binder

function scenario = makeScenario(options)
    % MAKESCENARIO Tethered three-body Kalman-Bucy scenario in the classical CR3BP.
    %   scenario = kalmanBucySupport.makeScenario(options) builds everything the
    %   demo shares between runs, from options (kalmanBucySupport.demoOptions):
    %     config            coa.sim.ScenarioConfig with duration_s set; supplies
    %                       the halo, tether, spin, spring-damper and
    %                       initial sigmas; its process noise is
    %                       options.process_noise_psd in solver units.
    %     mu                Earth-Moon mass ratio of the classical CR3BP.
    %     length_km, time_s Nondimensional units (config.length_scale and
    %                       config.time_scale).
    %     truth_state       18x1 nominal initial truth [r1; r2; r3; v1; v2; v3].
    %     initial_covariance, initial_factor
    %                       18x18 P0 and its factor (P0 = factor * factor').
    %     dynamics          [f, F, W] = dynamics(t, x) for the filter and truth.
    %     measurement_model [h, H, R] = measurement_model(x): positions of all
    %                       three bodies, H = [I9, 0], R the noise PSD.
    %     noise_factor      [~, G] = noise_factor(x): W = G G'.
    %     duration, record_step, switch_rate
    %                       Nondimensional run length, record sampling interval
    %                       and solver-switch rate.
    %   The frame is the constant CR3BP rotating frame (unit separation, unit
    %   rate), so no ephemeris is needed and the pulsating-frame quantities of
    %   coa.tether.threeBodyRhs reduce to the classical problem.
    arguments
        options (1, 1) struct
    end

    config = coa.sim.ScenarioConfig('duration_s', options.duration_s);

    % An acceleration PSD has units L^2/T^3; length_scale is in km.
    length_scale_m = coa.util.metersPerKilometer() * config.length_scale;
    psd_scale = config.time_scale^3 / length_scale_m^2;
    config.process_noise = structfun(@(psd) psd * psd_scale, ...
                                     options.process_noise_psd, ...
                                     'UniformOutput', false);
    scenario.config = config;
    scenario.mu = options.mu;
    scenario.length_km = config.length_scale;
    scenario.time_s = config.time_scale;
    scenario.duration = config.duration;
    scenario.record_step = options.record_step_s / config.time_scale;
    scenario.switch_rate = options.switch_rate_per_s * config.time_scale;

    % Constant frame: separation 1 and no pulsation.
    frame = struct('separation', 1, 'separation_rate', 0, 'separation_accel', 0);
    free = @(~, x) coa.orbit.cr3bp(x, options.mu);
    eta = config.mass_2_fraction;
    noise = config.process_noise;
    system = struct('eta', eta, 'frame', frame, 'config', config, ...
                    'free', free, 'noise', noise);
    scenario.dynamics = @(t, x) tetherDynamics(t, x, system);
    scenario.noise_factor = @(x) coa.filter.processNoise(x, eta, noise);

    % Measurement: position of each body, noise PSD sigma^2 * tau per rotating
    % axis (anisotropic when the sigmas differ), the same for every body.
    sigma = options.noise_sigma_m(:) * 1e-3 / config.length_scale;
    tau = options.noise_tau_s / config.time_scale;
    H = [eye(9), zeros(9)];
    R = kron(eye(3), diag(sigma.^2)) * tau;
    scenario.noise_density = R;
    scenario.measurement_model = @(x) positionModel(x, H, R);

    % Truth: the tether about the halo state, the payload placed to meet the
    % catch mechanism (body 2) at the end of the run, as in tetherFilterDemo.
    start = struct('length', config.tether_length_km / config.length_scale, ...
                   'length_rate', config.tether_length_rate, ...
                   'spin_rate', config.spin_rate * config.time_scale, ...
                   'direction', config.tether_direction);
    tether = coa.tether.initialState(config.halo_state, eta, start);
    tether_rhs = @(t, x) scenario.dynamics(t, x);
    payload_rhs = @(~, x) [x(4:6); coa.orbit.cr3bp(x, options.mu)];
    scenario.truth_state = ...
        coa.sim.internal.truth.rendezvousState(tether, config.duration, ...
                                               tether_rhs, payload_rhs);
    [scenario.initial_covariance, scenario.initial_factor] = ...
        coa.sim.internal.initial.initialCovariance(config);
end

function [rate, jacobian, density] = tetherDynamics(time, x, system)
    % Drift, Jacobian and process-noise density of the tethered system.
    reference = coa.sim.internal.initial.tetherReference(time, system.config);
    if nargout > 1
        [rate, jacobian] = coa.tether.threeBodyRhs(time, x, system.eta, ...
                                                   system.frame, reference, ...
                                                   system.free);
        density = coa.filter.processNoise(x, system.eta, system.noise);
    else
        rate = coa.tether.threeBodyRhs(time, x, system.eta, system.frame, ...
                                       reference, system.free);
    end
end

function [predicted, jacobian, density] = positionModel(x, jacobian, density)
    % Linear position measurement of all three bodies.
    predicted = jacobian * x;
end
