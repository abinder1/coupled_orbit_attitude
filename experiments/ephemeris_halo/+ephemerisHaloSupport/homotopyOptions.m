% Copyright (c) 2026 Andrew Binder

function options = homotopyOptions()
    % HOMOTOPYOPTIONS Settings for the single-epoch ephemeris halo experiment.
    %   options = ephemerisHaloSupport.homotopyOptions() returns the DE440
    %   configuration, solver scales, halo seed, padding, tolerances and plots.
    base = coa.sim.ScenarioConfig();
    options.config_path = coa.sim.ephemerisConfigPath();
    % Perigee search: from the scenario's ephemeris start, ET TDB seconds past
    % J2000, over search_days days, longer than the 27.55-day anomalistic
    % month so the window holds a perigee.
    options.search_start_et = base.ephemeris_start_et;
    options.search_days = 35;

    % The tether filter's scales (km, s) and CR3BP halo seed (nondimensional).
    options.length_scale = base.length_scale;
    options.time_scale = base.time_scale;
    options.halo_state = base.halo_state;
    options.period_guess = base.halo_period;

    % Four revolutions, one patch each: two retained, starting at the
    % perigee, with one padding revolution on each side. One segment per
    % revolution is the fewer-patches setting that ran fastest (results
    % note, docs/notes/ephemeris_halo_perigee_results.md).
    options.revolutions = 4;
    options.per_revolution = 1;
    options.retained_revolutions = 2;
    options.padding_before = 1;

    % DE440 window margin on each side of the run, days.
    options.epoch_margin_days = 5;

    % KKT residual and Newton step tolerances (solver units), far looser than
    % the correctors' 1e-11 and 1e-10 defaults, for speed; the loose residual
    % weakens the stationarity check (results note).
    options.residual_tolerance = 3e-5;
    options.step_tolerance = 3e-4;

    % Pseudo-arclength step control (coa.shooting.pseudoArclength): steps
    % are arclength in the unknowns and epsilon. A 1.1 first step with a
    % contraction guard of 1.5 (above the 0.5 default, so a first correction
    % may grow) landed on epsilon = 1 in one accepted step, the fastest
    % passing run (results note). The corrector iteration limit 8 and
    % target 4 were found by trial; no derivation.
    options.continuation = struct('initial_step', 1.1, ...
                                  'max_step', 1.1, ...
                                  'max_corrector_iterations', 8, ...
                                  'target_iterations', 4, ...
                                  'max_contraction', 1.5);

    % Continuation ode113 tolerance: 3e-7 was the fastest passing setting
    % (results note). The run's segment defect is now 6.17e-8, against the
    % 1e-7 gate.
    options.segment = struct('ode', odeset('RelTol', 3e-7, 'AbsTol', 3e-7));

    % Independent validation: the frame check failed the 1e-7 gate at looser
    % tolerances and passed at 3e-14, near double precision (results
    % note). The 1e-7 gate is the coarse solver-unit threshold for
    % continuity, frame agreement and the perigee anchor.
    options.validation_ode = odeset('RelTol', 3e-14, 'AbsTol', 3e-14);
    options.validation_tolerance = 1e-7;
    % false reports the frame check without gating on it, for an arc too long
    % for one propagation to follow the unstable halo.
    options.enforce_frame_check = true;

    % Cap on the weighted least-change cost of every accepted point; a run
    % that exceeds it fails validation when enforced.
    options.cost_limit = 1e-3;
    options.enforce_cost_limit = true;

    % Outputs: per-attempt frames off, 160 samples per segment for the
    % validation propagations and figures, figures saved.
    options.save_continuation_frames = false;
    options.samples_per_segment = 160;
    options.plot_modes = struct('path', 'save', 'geometry', 'save', ...
                                'validation', 'save');
    options.output_folder = coa.figures.outputFolder("ephemeris_halo");
    options.plot_formats = ["png", "pdf"];
    options.plot_resolution = 300;
end
