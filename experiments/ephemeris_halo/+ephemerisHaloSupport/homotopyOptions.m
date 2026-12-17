% Copyright (c) 2026 Andrew Binder

function options = homotopyOptions()
    % HOMOTOPYOPTIONS Settings for the single-epoch ephemeris halo experiment.
    %   options = ephemerisHaloSupport.homotopyOptions() returns the DE440
    %   configuration, solver scales, halo seed, padding, tolerances and plots.
    base = coa.sim.ScenarioConfig();
    experiment_folder = fileparts(fileparts(mfilename('fullpath')));
    root = fileparts(fileparts(experiment_folder));
    options.config_path = fullfile(root, 'experiments', 'tether_filter', ...
                                   'ephemeris-truth-config.json');
    options.search_start_et = base.ephemeris_start_et;
    options.search_days = 35;
    options.length_scale = base.length_scale;
    options.time_scale = base.time_scale;
    options.halo_state = base.halo_state;
    options.period_guess = base.halo_period;
    options.revolutions = 4;
    options.per_revolution = 1;
    options.retained_revolutions = 2;
    options.padding_before = 1;
    options.epoch_margin_days = 5;
    options.residual_tolerance = 3e-5;
    options.step_tolerance = 3e-4;
    options.continuation = struct('initial_step', 1.1, ...
                                  'max_step', 1.1, ...
                                  'max_corrector_iterations', 8, ...
                                  'target_iterations', 4, ...
                                  'max_contraction', 1.5);
    options.segment = struct('ode', odeset('RelTol', 3e-7, 'AbsTol', 3e-7));
    options.validation_ode = odeset('RelTol', 3e-14, 'AbsTol', 3e-14);
    options.validation_tolerance = 1e-7;
    options.cost_limit = 1e-3;
    options.enforce_cost_limit = true;
    options.save_continuation_frames = false;
    options.samples_per_segment = 160;
    options.plot_modes = struct('path', 'save', 'geometry', 'save', ...
                                'validation', 'save');
    timestamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss_SSS'));
    options.output_folder = fullfile(root, 'runs', 'ephemeris_halo', timestamp);
end
