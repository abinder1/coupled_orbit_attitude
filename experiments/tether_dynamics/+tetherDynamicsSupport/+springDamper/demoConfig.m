% Copyright (c) 2026 Andrew Binder

function config = demoConfig()
    % DEMOCONFIG Settings for tetherSpringDamperAccelDemo.
    %   config = tetherDynamicsSupport.springDamper.demoConfig() returns the
    %   physical, numerical and comparison parameters.

    % Earth-Moon CR3BP and the tether, as in tetherHaloDemo.
    config.length_scale = 384400;             % Earth-Moon length unit [km]
    config.time_scale = 375190.258892627;     % Earth-Moon time unit [s]
    config.mu = 0.012150585;                  % Moon's mass fraction

    config.tether_length_km = 200;
    config.spin_rate = 2 * pi / (55 * 60);    % Inertial rate [rad/s]
    config.mass_2_fraction = 0.5;
    config.tether_direction = [1; 0; 0];      % From the center of mass to m1
    config.halo_state = [0.831987145310294; 0; 0.12575552414079; ...
                         0; 0.239887839725451; 0];
    config.duration_s = 24 * 3600;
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
    config.ode_options = odeset('RelTol', 1e-9, 'AbsTol', 1e-12);

    % Case drawn in the single-Ldot panels.
    config.plot_length_rate_mps = 0.5;
    config.show_plots = true;
end
