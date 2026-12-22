% Copyright (c) 2026 Andrew Binder

function config = demoConfig()
    % DEMOCONFIG Settings for tetherSpringDamperAccelDemo.
    %   config = tetherDynamicsSupport.demoConfig() returns the
    %   physical, numerical and comparison parameters, and the figure
    %   settings plot_modes and output_folder (coa.figures.finish).

    % Earth-Moon CR3BP scales, tether and halo of the filter scenario
    % (coa.sim.ScenarioConfig), as in tetherHaloDemo, with JPL's mass ratio.
    scenario = coa.sim.ScenarioConfig();
    config.length_scale = scenario.length_scale;          % [km]
    config.time_scale = scenario.time_scale;              % [s]
    config.mu = coa.orbit.jplMassRatio();                 % Moon's mass fraction

    config.tether_length_km = scenario.tether_length_km;
    config.spin_rate = scenario.spin_rate;                % Inertial rate [rad/s]
    config.mass_2_fraction = scenario.mass_2_fraction;
    config.tether_direction = scenario.tether_direction;  % Center of mass to m1
    config.halo_state = scenario.halo_state;
    config.duration_s = coa.util.secondsPerDay();
    config.duration = config.duration_s / config.time_scale;

    % Broken constraint: the tether starts with this much extra length and
    % length rate relative to the reference L_0 and Ldot.
    config.initial_length_error_km = 5;
    config.initial_length_rate_error_mps = 0.1;

    % Critical damping: k = omega_n^2 and c = 2 * omega_n.
    config.frequency_ratio = 1;               % omega_n / spin rate
    config.length_rate_values_mps = [-0.5, -0.25, 0, 0.25, 0.5];
    config.settle_tolerance_m = 1;

    % Sampling and solver settings.
    config.early_hours = 3;                   % Window for transient plots
    config.sample_count = 1441;
    config.early_sample_count = 721;          % Extra samples in early_hours
    config.ode_options = odeset('RelTol', 1e-9, 'AbsTol', 1e-12);

    % Case drawn in the single-Ldot panels.
    config.plot_length_rate_mps = 0.5;

    % Each plot is "off", "show" (on screen), "save" (to file, hidden) or
    % "both"; saved plots go to a new runs/tether_dynamics/<timestamp>.
    config.plot_modes = struct('error_histories', "show", 'forces', "show", ...
                               'trajectory_difference', "show", ...
                               'geometry', "show", 'cost', "show");
    config.output_folder = coa.figures.outputFolder("tether_dynamics");
end
