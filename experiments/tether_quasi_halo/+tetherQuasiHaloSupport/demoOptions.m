% Copyright (c) 2026 Andrew Binder

function options = demoOptions()
    % DEMOOPTIONS Settings for the tether-on-quasi-halo demo.
    %   options = tetherQuasiHaloSupport.demoOptions() returns:
    %     config_path     DE440 settings (the tether filter's JSON file)
    %     halo_path       the saved quasi-halo in data/ephemeris_halo/
    %     start_et        tether start epoch, ET/TDB seconds past J2000 on the
    %                     quasi-halo; [] starts at the retained perigee.
    %                     start_et + duration_days must also lie on it.
    %     spin_phase_deg  tether direction (body 2 toward body 1) at start,
    %                     measured about +z from the rotating +x axis [deg]
    %     duration_days   propagation length [days]
    %     samples_per_spin  plot samples per inertial spin period
    %     plot_modes      per figure (quasi_halo, tether, deviation): 'off',
    %                     'save' (files only), 'show' (window only) or
    %                     'both' (files and window); see
    %                     coa.figures.checkModes
    %     output_folder   run folder under runs/tether_quasi_halo/
    %     plot_formats, plot_resolution  editable .fig and 600 dpi .png
    %                     files, in place of coa.figures.finish's defaults
    %   The spin axis (+z) and spin rate are the coa.sim.ScenarioConfig values.

    % Inputs, located from this file's place in the repository.
    experiment_folder = fileparts(fileparts(mfilename('fullpath')));
    root = fileparts(fileparts(experiment_folder));
    options.config_path = coa.sim.ephemerisConfigPath();
    options.halo_path = fullfile(root, 'data', 'ephemeris_halo', ...
                                 'de440_perigee_20261224_8rev_2pad.mat');

    % Run settings.
    options.start_et = [];
    options.spin_phase_deg = 0;
    options.duration_days = 7;
    options.samples_per_spin = 48;

    options.plot_modes = struct('quasi_halo', 'both', 'tether', 'both', ...
                                'deviation', 'both');

    % Each run writes to its own time-stamped folder, as print-ready files.
    options.output_folder = coa.figures.outputFolder("tether_quasi_halo");
    options.plot_formats = ["fig", "png"];
    options.plot_resolution = 600;
end
