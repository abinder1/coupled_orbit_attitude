% Copyright (c) 2026 Andrew Binder

function options = defaultOptions()
    % DEFAULTOPTIONS Settings for the phase-free homotopy prototype.
    %   options = phaseFreeSupport.defaultOptions() returns the DE440
    %   configuration, halo seed and solver scales (shared with the
    %   fixed-phase experiment in experiments/ephemeris_halo/), the phase-free
    %   mesh, cost weights, ODE and continuation settings. buildSetup fills
    %   any field missing from a caller's struct from these defaults.
    %   Fields (units: solver time, CR3BP Kepler time for phases):
    %     revolutions              span T in halo revolutions of Kepler time
    %                              (duration, in solver time, overrides it)
    %     segments_per_revolution  fixed uniform mesh density (D2)
    %     phase_degree             LGL degree q of delta per segment
    %     quadrature_nodes         Gauss-Legendre nodes per segment
    %     fourier_samples          N samples of the halo for eq:pfe-fourier
    %     theta0                   start phase of the halo at tau_1 (eq:pfe-start)
    %     weights                  6-by-6 W on the scaled error S (eq:pfe-cost)
    %     m_sigma                  rate weight; [] derives it from slip_fraction
    %     slip_fraction            phase-slip closure time as a fraction of T
    %                              (eq:pfe-slip), using the orbit-mean
    %                              stiffness h'' W h'
    %     ode                      segment integration tolerances
    %     use_parallel             propagate segments in a parfor
    root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
    base = coa.sim.ScenarioConfig();
    options.config_path = fullfile(root, 'experiments', 'tether_filter', ...
                                   'ephemeris-truth-config.json');
    options.search_start_et = base.ephemeris_start_et;
    options.search_days = 35;
    options.perigee_index = 1;
    options.length_scale = base.length_scale;
    options.time_scale = base.time_scale;
    options.halo_state = base.halo_state;
    options.period_guess = 2.78261469;
    options.epoch_margin_days = 5;

    options.revolutions = 2;
    options.duration = [];
    options.segments_per_revolution = 4;
    options.phase_degree = 4;
    options.quadrature_nodes = 32;
    options.fourier_samples = 512;
    options.theta0 = 0;
    options.weights = eye(6);
    options.m_sigma = [];
    options.slip_fraction = 0.1;

    options.ode = odeset('RelTol', 3e-7, 'AbsTol', 3e-7);
    options.use_parallel = false;
    options.residual_tolerance = 3e-5;
    options.step_tolerance = 3e-4;
    options.continuation = struct('initial_step', 0.2, 'max_step', 1.1, ...
                                  'max_corrector_iterations', 8, ...
                                  'target_iterations', 4, ...
                                  'max_contraction', 1.5);
end
